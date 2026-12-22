* Simulation study.
*
* Focal: binary x; base covariate: age (3 levels). Scenario families:
*   mixed     each z is caused by x and by a latent confounder u of x (as round 1):
*             bin15, common, count, strong, logit, rare, smalln, cluster, survey
*   confound  z -> x and z -> y only (pure confounding)
*   mediate   x -> z -> y only (pure mediation, no confounding)
*   ordered   x -> M1 -> M2 -> y, plus x -> M2 (two causally ordered mediators)
*   heavy     PPML-like counts with large, correlated effects (strong non-additivity)
*   many      K = 10 groups; exact Shapley vs 100 random orderings
* Outcomes: binary under a log link (prevalence 3%, 15% or 40%, probabilities
* capped at 0.99 and the cap counted), overdispersed counts, Poisson counts, or
* binary under a logit link (analysed with family(logit)).

capture program drop dgp2
program define dgp2, rclass
    syntax , N(integer) Scen(string)
    clear
    quietly set obs `n'
    * id fixes the order of ties in the sorts below, which Stata otherwise breaks
    * arbitrarily (independently of the seed)
    gen long id = _n
    gen byte age = 1 + floor(3 * runiform())
    local s = cond("`scen'" == "strong", 2, 1)
    local fam binlog
    local a -2.6
    if "`scen'" == "common" local a -1.45
    if "`scen'" == "rare"   local a -4.2
    if inlist("`scen'", "count", "strong") local fam nb
    if "`scen'" == "logit" local fam logit
    gen double cl = 0
    gen double pe = 0
    if "`scen'" == "cluster" {
        gen long clus = ceil(_n / 20)
        bysort clus (id): gen double ce = rnormal(0, 0.6) if _n == 1
        bysort clus (id): replace ce = ce[1]
        replace cl = ce
    }
    if "`scen'" == "survey" {
        * strata x 2 PSUs of ~33 people (30 strata at n = 2,000); PSU effects; unequal weights
        local ns = max(1, round(`n' / 66))
        gen long strat = 1 + mod(_n - 1, `ns')
        gen byte psu = 1 + mod(floor((_n - 1) / `ns'), 2)
        bysort strat psu (id): gen double pe0 = rnormal(0, 0.5) if _n == 1
        bysort strat psu (id): replace pe = pe0[1]
    }
    gen double u = rnormal() + cl + pe
    if inlist("`scen'", "mixed", "bin15", "common", "count", "strong", "logit", "rare") | inlist("`scen'", "smalln", "cluster", "survey") {
        if "`scen'" == "cluster" {
            * focal variable constant within clusters (a family- or area-level exposure)
            bysort clus (id): gen byte x = runiform() < invlogit(-0.7 + 1.5 * ce) if _n == 1
            bysort clus (id): replace x = x[1]
        }
        else gen byte x = runiform() < invlogit(-0.7 + 0.9 * u)
        gen double z1 = 0.5 * `s' * u + 0.4 * `s' * x + rnormal()
        gen byte z2 = runiform() < invlogit(-0.5 + 0.6 * `s' * u + 0.5 * `s' * x)
        gen byte z3 = 1 + (runiform() < invlogit(-0.3 + 0.5 * `s' * u)) + (runiform() < invlogit(-0.8 + 0.6 * `s' * x))
        gen double z4 = rnormal()
        gen double lin = 0.4 * x + 0.25 * `s' * z1 + 0.4 * `s' * z2 + 0.2 * `s' * (z3 == 2) + 0.4 * `s' * (z3 == 3) ///
            + 0.3 * z4 + 0.1 * age + 0.4 * (cl + pe)
        return local groups "g1: c.z1 | g2: i.z2 | g3: i.z3 | g4: c.z4"
    }
    else if "`scen'" == "basecont" {
        * a continuous base covariate cb related to the focal variable and the
        * groups, entering the outcome nonlinearly (the mean model is misspecified)
        gen double cb = rnormal()
        gen byte x = runiform() < invlogit(-0.7 + 0.9 * u + 0.6 * cb)
        gen double z1 = 0.5 * u + 0.4 * x + 0.6 * cb + rnormal()
        gen byte z2 = runiform() < invlogit(-0.5 + 0.6 * u + 0.5 * x + 0.6 * cb)
        gen byte z3 = 1 + (runiform() < invlogit(-0.3 + 0.5 * u + 0.5 * cb)) + (runiform() < invlogit(-0.8 + 0.6 * x))
        gen double z4 = rnormal()
        gen double lin = 0.4 * x + 0.25 * z1 + 0.4 * z2 + 0.2 * (z3 == 2) + 0.4 * (z3 == 3) + 0.3 * z4 + 0.1 * age ///
            + 0.3 * cb + 0.15 * cb^2
        return local groups "g1: c.z1 | g2: i.z2 | g3: i.z3 | g4: c.z4"
    }
    else if "`scen'" == "confound" {
        gen double z1 = 0.6 * u + rnormal()
        gen byte z2 = runiform() < invlogit(-0.5 + 0.8 * u)
        gen byte z3 = 1 + (runiform() < invlogit(-0.3 + 0.6 * u)) + (runiform() < invlogit(-0.8 + 0.4 * u))
        gen double z4 = rnormal()
        gen byte x = runiform() < invlogit(-0.7 + 0.4 * u + 0.3 * z1 + 0.5 * z2 + 0.3 * (z3 == 3))
        gen double lin = 0.4 * x + 0.25 * z1 + 0.4 * z2 + 0.2 * (z3 == 2) + 0.4 * (z3 == 3) + 0.3 * z4 + 0.1 * age
        return local groups "g1: c.z1 | g2: i.z2 | g3: i.z3 | g4: c.z4"
    }
    else if "`scen'" == "mediate" {
        gen byte x = runiform() < 0.4
        gen double z1 = 0.6 * x + rnormal()
        gen byte z2 = runiform() < invlogit(-0.5 + 0.8 * x)
        gen byte z3 = 1 + (runiform() < invlogit(-0.3 + 0.5 * x)) + (runiform() < invlogit(-0.8 + 0.7 * x))
        gen double z4 = rnormal()
        gen double lin = 0.4 * x + 0.25 * z1 + 0.4 * z2 + 0.2 * (z3 == 2) + 0.4 * (z3 == 3) + 0.3 * z4 + 0.1 * age
        return local groups "g1: c.z1 | g2: i.z2 | g3: i.z3 | g4: c.z4"
    }
    else if "`scen'" == "ordered" {
        gen byte x = runiform() < 0.4
        gen double m1 = 0.8 * x + rnormal()
        gen byte m2 = runiform() < invlogit(-1 + 0.8 * m1 + 0.3 * x)
        gen double lin = 0.3 * x + 0.3 * m1 + 0.6 * m2 + 0.1 * age
        return local groups "m1: c.m1 | m2: i.m2"
    }
    else if "`scen'" == "heavy" {
        gen byte x = runiform() < invlogit(-0.5 + 1.0 * u)
        gen double z1 = 0.9 * u + 0.6 * x + 0.6 * rnormal()
        gen double z2 = 0.7 * z1 + 0.5 * x + 0.6 * rnormal()
        gen byte z3 = 1 + (runiform() < invlogit(-0.3 + 1.0 * u)) + (runiform() < invlogit(-0.8 + 1.0 * z1))
        gen double z4 = 0.5 * z2 + rnormal()
        gen double lin = 0.4 * x + 0.8 * z1 + 0.6 * z2 + 0.6 * (z3 == 2) + 1.2 * (z3 == 3) + 0.4 * z4 + 0.1 * age
        local fam pois
        local a -1
        return local groups "g1: c.z1 | g2: c.z2 | g3: i.z3 | g4: c.z4"
    }
    else if "`scen'" == "many" {
        gen byte x = runiform() < invlogit(-0.7 + 0.9 * u)
        local gl
        forvalues k = 1/10 {
            if `k' <= 8 gen double z`k' = 0.4 * u + 0.3 * x + rnormal()
            else gen byte z`k' = runiform() < invlogit(-0.3 + 0.5 * u + 0.4 * x)
            local gl `gl' `=cond(`k' > 1, "|", "")' g`k': `=cond(`k' <= 8, "c.", "i.")'z`k'
        }
        gen double lin = 0.4 * x + 0.1 * age
        forvalues k = 1/10 {
            replace lin = lin + 0.12 * z`k'
        }
        local fam nb
        return local groups "`gl'"
    }
    if "`fam'" == "binlog" {
        gen double pr = exp(`a' + lin)
        quietly count if pr > 0.99
        return scalar capped = r(N) / _N
        gen byte y = runiform() < min(pr, 0.99)
    }
    else if "`fam'" == "logit" {
        gen byte y = runiform() < invlogit(-1.8 + lin)
        return scalar capped = 0
    }
    else if "`fam'" == "nb" {
        gen double y = rpoisson(exp(-0.5 + lin) * rgamma(1, 1))
        return scalar capped = 0
    }
    else {
        gen double y = rpoisson(exp(`a' + lin))
        return scalar capped = 0
    }
    if "`scen'" == "survey" {
        gen double pw = exp(0.6 * z1 - 0.3 * x)
    }
    return local family = cond("`scen'" == "logit", "logit", "poisson")
    return local base = cond("`scen'" == "basecont", "i.age c.cb", "i.age")
end

* One replication: omission game with analytic SE, inclusion game, naive and
* weighted linearisations, singletons; scenario-specific extras.
capture program drop sim2_rep
program define sim2_rep, rclass
    syntax , N(integer) Scen(string)
    dgp2, n(`n') scen(`scen')
    local G `"`r(groups)'"'
    local fam `r(family)'
    local B `r(base)'
    return scalar capped = r(capped)
    local wopt
    local vopt
    if "`scen'" == "cluster" local vopt vce(cluster clus)
    if "`scen'" == "survey" {
        local wopt [pweight = pw]
        local vopt vce(survey) strata(strat) psu(psu)
    }
    local perm
    timer clear 1
    timer on 1
    glmdecomp y `wopt', focal(i.x) base(`B') groups(`G') family(`fam') `vopt' notable
    timer off 1
    quietly timer list 1
    return scalar secs = r(t1)
    local K : word count `r(groups)'
    return scalar K = `K'
    return scalar change = r(change)
    return scalar se_change = r(se_change)
    return scalar df = r(df)
    return scalar check = r(check)
    matrix P = r(contrib)
    matrix SE = r(se)
    matrix A = r(alone)
    matrix NV = r(naive)
    matrix WL = r(wlin)
    forvalues k = 1/`K' {
        return scalar phi`k' = P[1, `k']
        return scalar se`k' = SE[1, `k']
        return scalar alone`k' = A[1, `k']
        return scalar naive`k' = NV[1, `k']
        return scalar wlin`k' = WL[1, `k']
    }
    glmdecomp y `wopt', focal(i.x) base(`B') groups(`G') family(`fam') game(include) notable nose
    matrix PI = r(contrib)
    forvalues k = 1/`K' {
        return scalar inc`k' = PI[1, `k']
    }
    if "`scen'" == "cluster" {
        glmdecomp y, focal(i.x) base(`B') groups(`G') family(`fam') notable
        matrix SR = r(se)
        forvalues k = 1/`K' {
            return scalar ser`k' = SR[1, `k']
        }
        return scalar ser_change = r(se_change)
    }
    if "`scen'" == "many" {
        timer clear 2
        timer on 2
        glmdecomp y, focal(i.x) base(`B') groups(`G') family(`fam') permutations(100) notable nose
        timer off 2
        quietly timer list 2
        return scalar secs_mc = r(t2)
        matrix M = r(contrib)
        forvalues k = 1/`K' {
            return scalar mc`k' = M[1, `k']
        }
    }
end

* Naive stratified PSU bootstrap (the round-1 NHANES method) for the survey
* scenario: percentile intervals from B replicates.
capture program drop sim2_svyboot
program define sim2_svyboot, rclass
    syntax , N(integer) Reps(integer)
    dgp2, n(`n') scen(survey)
    local G `"`r(groups)'"'
    local B `r(base)'
    egen long psuid = group(strat psu)
    glmdecomp y [pweight = pw], focal(i.x) base(`B') groups(`G') family(poisson) vce(survey) strata(strat) psu(psu) notable
    matrix P = r(contrib)
    matrix SE = r(se)
    local ch = r(change)
    local sech = r(se_change)
    local df = r(df)
    quietly bootstrap c1 = r(c_g1) c2 = r(c_g2) c3 = r(c_g3) c4 = r(c_g4) t = r(change), reps(`reps') ///
        strata(strat) cluster(psuid) nodots: ///
        glmdecomp y, focal(i.x) base(`B') groups(`G') family(poisson) pwvar(pw) notable nose
    matrix CI = e(ci_percentile)
    forvalues k = 1/4 {
        return scalar phi`k' = P[1, `k']
        return scalar se`k' = SE[1, `k']
        return scalar blo`k' = CI[1, `k']
        return scalar bhi`k' = CI[2, `k']
    }
    return scalar change = `ch'
    return scalar se_change = `sech'
    return scalar blo5 = CI[1, 5]
    return scalar bhi5 = CI[2, 5]
    return scalar df = `df'
end

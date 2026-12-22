{smcl}
{* *! version 0.5.0  22dec2026}{...}
{viewerjumpto "Syntax" "glmdecomp##syntax"}{...}
{viewerjumpto "Description" "glmdecomp##description"}{...}
{viewerjumpto "Examples" "glmdecomp##examples"}{...}
{viewerjumpto "Reading the output" "glmdecomp##output"}{...}
{viewerjumpto "Options" "glmdecomp##options"}{...}
{viewerjumpto "Large models" "glmdecomp##large"}{...}
{viewerjumpto "Stored results" "glmdecomp##results"}{...}
{viewerjumpto "References" "glmdecomp##references"}{...}
{title:Title}

{p2colset 5 18 20 2}{...}
{p2col:{cmd:glmdecomp} {hline 2}}Which added controls account for the change in a coefficient?{p_end}
{p2colreset}{...}


{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmd:glmdecomp} {depvar} {ifin} {weight}{cmd:,}
{opt foc:al(term)}
{cmdab:gr:oups(}{it:name}{cmd::} {it:terms} [{cmd:|} {it:name}{cmd::} {it:terms} ...]{cmd:)}
[{it:options}]

{synoptset 26 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Model}
{p2coldent:* {opt foc:al(term)}}the term whose coefficient is decomposed, e.g. {cmd:i.female}{p_end}
{p2coldent:* {opt gr:oups()}}the groups of added controls, separated by {cmd:|}{p_end}
{synopt:{opt base(terms)}}controls in both the base and the full model{p_end}
{synopt:{opt f:amily(name)}}{cmd:poisson} (default), {cmd:logit} or {cmd:gaussian}{p_end}
{synopt:{opt off:set(varname)}}term with its coefficient fixed at 1{p_end}
{synopt:{opt exp:osure(varname)}}include ln({it:varname}) with its coefficient fixed at 1{p_end}

{syntab:Standard errors}
{synopt:{cmd:vce(robust)}}heteroskedasticity-robust; the default{p_end}
{synopt:{cmd:vce(cluster} {it:v1} [{it:v2}]{cmd:)}}one-way or two-way clustered{p_end}
{synopt:{cmd:vce(survey)}}survey linearisation; needs {opt psu()}, and normally {opt str:ata()} and pweights{p_end}
{synopt:{opt nose}}skip the standard errors (for {helpb bootstrap} or {helpb jackknife}){p_end}

{syntab:Advanced}
{synopt:{opt game(name)}}{cmd:omit} (default) or {cmd:include}, a sensitivity analysis{p_end}
{synopt:{opt perm:utations(#)}}use # random orders instead of every order{p_end}
{synopt:{opt seed(#)}}seed for the random orders{p_end}
{synopt:{opt max:exact(#)}}largest number of groups handled exactly; default 12{p_end}
{synopt:{opt pwv:ar(varname)}}sampling weights, for prefixes that reject weights{p_end}
{synopt:{opt l:evel(#)}}confidence level; default {cmd:level(95)}{p_end}
{synopt:{opt notab:le}}do not print the table{p_end}
{synoptline}
{p 4 6 2}* required. Factor variables and interactions are allowed in {opt base()} and {opt groups()}.{p_end}
{p 4 6 2}{cmd:pweight}s, {cmd:aweight}s and {cmd:fweight}s are allowed; {cmd:aweight}s are treated as sampling weights.{p_end}


{marker description}{...}
{title:Description}

{pstd}
You add controls to a regression and the coefficient you care about moves.
{cmd:glmdecomp} tells you how much of that movement belongs to each group of
controls, with standard errors.

{pstd}
It works for Poisson regression (including PPML and Poisson models for
prevalence ratios), logit and least squares. For least squares it gives the
decomposition of Gelbach (2016). It does {it:not} cover probit, negative
binomial, log-binomial, Cox or other survival models.

{pstd}
A group's contribution is how far the coefficient moves when that group is
switched off, with the other groups held exactly as the full model has them,
averaged over every order in which the groups could be switched off (a Shapley
value). The contributions add up exactly to the change and do not depend on
the order in which you list the groups.


{marker examples}{...}
{title:Examples}

{pstd}Do ice-cream stands on the beach sell more because of the tourists, the
sunshine or the region? (Simulated data, installed with the command.){p_end}
{phang2}{stata sysuse icecream, clear:. sysuse icecream, clear}{p_end}
{phang2}{stata "glmdecomp sales, focal(i.beach) groups(tourists: tourists | sunshine: sunshine | region: i.region)":. glmdecomp sales, focal(i.beach) groups(tourists: tourists | sunshine: sunshine | region: i.region)}{p_end}

{pstd}The gap in high blood pressure between Black and white adults, with a
survey design (NHANES II; needs an internet connection).{p_end}
{phang2}{stata webuse nhanes2, clear:. webuse nhanes2, clear}{p_end}
{phang2}{stata keep if inlist(race, 1, 2):. keep if inlist(race, 1, 2)}{p_end}
{phang2}{stata "glmdecomp highbp [pweight = finalwgt], focal(i.black) base(c.age##c.age i.female) groups(bmi: c.bmi##c.bmi | metabolic: i.diabetes c.tcresult | place: i.region i.rural | household: i.hsizgp) vce(survey) strata(strata) psu(psu)":. glmdecomp highbp [pweight = finalwgt], focal(i.black) base(c.age##c.age i.female) groups(bmi: c.bmi##c.bmi | metabolic: i.diabetes c.tcresult | place: i.region i.rural | household: i.hsizgp) vce(survey) strata(strata) psu(psu)}{p_end}


{marker output}{...}
{title:Reading the output}

{pstd}The first example prints{p_end}

{asis}
Decomposition of the change in 1.beach (poisson, log ratio scale; game: omit)
Observations:        1,000   Std. err.: robust
Base   0.76628   full   0.28797   change (base - full)   0.47831 (se 0.03665)
As ratios: base  2.1517   full  1.3337   base/full  1.6133
------------------------------------------------------------------------------
Group           Contribution Std. err.  [95% conf. interval] Share %    Secant
------------------------------------------------------------------------------
tourists             0.28646   0.02501    0.23745    0.33548    59.9   0.28634
sunshine             0.19135   0.02240    0.14745    0.23525    40.0   0.19150
region               0.00050   0.00182   -0.00307    0.00407     0.1   0.00047
------------------------------------------------------------------------------
Secant: a second exact split, as a check; it should be close to Contribution.
Non-additivity: 0.01044   Moment-matching check (should be near 0): 1.1e-16
{smcl}

{phang}o  {bf:The change.} Stands on the beach sell 2.15 times as much as others in
the base model and 1.33 times as much in the full model. Adding the three
groups lowers the log ratio by 0.478.

{phang}o  {bf:Contribution.} Tourists contribute 0.286 of that, or 60%, and sunshine
0.191, or 40%. Region has no effect on sales in these data, and its interval
includes zero. A {it:positive} contribution means that adjusting for the group
lowers the coefficient; a {it:negative} one means that it raises it.

{phang}o  {bf:Share %.} The contribution as a percentage of the change. Shares can
exceed 100% when other groups move the coefficient the other way. They are not
shown when the interval for the change includes zero, because a percentage of
something that may be zero is not informative.

{phang}o  {bf:Secant.} A second exact way of splitting the change. It should be close
to the main column. If it is not, the answer depends on the method of
splitting, and you should report both.

{phang}o  {bf:Non-additivity.} How far the change exceeds the sum of the groups'
effects when each is switched off alone. When it is small, any reasonable
method of splitting gives about the same answer.

{phang}o  {bf:Moment-matching check.} A numerical check on the method. It should be
around 1e-10 or smaller.

{pstd}
Contributions describe how two fitted models differ. They are not causal
effects. If one group causes another, the path they share is credited to the
group closest to the outcome; use a mediation analysis to separate causal
pathways.


{marker options}{...}
{title:Options}

{phang}{opt focal(term)} must have a single coefficient: a 0/1 variable
({cmd:i.female}) or a continuous one ({cmd:c.income}).

{phang}{opt groups()} lists the added controls, for example
{cmd:groups(work: i.employed hours | family: i.married kids)}. A group cannot
contain the focal variable or an interaction with it, because that changes what
the focal coefficient means, and cannot share a variable with {opt base()}.

{phang}{opt family(name)}: {cmd:poisson} has a log link and does not need a
count outcome; {cmd:logit} takes outcomes from 0 to 1; {cmd:gaussian} is least
squares. Under {cmd:logit}, a control unrelated to the focal variable can still
receive a contribution, because odds ratios change when any predictor of the
outcome is added. For ratios, {cmd:poisson} avoids this.

{phang}{cmd:vce(survey)} uses the t distribution with (number of PSUs - number
of strata) degrees of freedom. A stratum with one PSU gives missing standard
errors, as {helpb svy} does by default.

{phang}{cmd:game(include)} switches groups on from the base model instead of
off from the full model. Report both when they disagree.

{phang}{opt permutations(#)}: exact results need 2^K refits for K groups.
Beyond {opt maxexact()} groups, use random orders. The contributions still add
up exactly, and the largest Monte Carlo standard error is reported.

{phang}{opt eform} is accepted so that older do-files still run. The ratios are
now always printed.


{marker large}{...}
{title:Large models}

{pstd}
Every dummy variable becomes a column in memory, so models with very many fixed
effects can be slow or run out of memory. A gravity
model with 18,360 observations, 272 exporter and importer effects, four groups
and two-way clustering takes about 20 seconds on a laptop. The command does not
absorb fixed effects.


{marker results}{...}
{title:Stored results}

{pstd}{cmd:glmdecomp} stores the following in {cmd:r()}. The right-hand
column gives the name used in the paper.{p_end}

{p2colset 5 26 28 2}{...}
{p2col:{it:Returned}}{it:In the paper}{p_end}
{p2line}
{p2col:{cmd:r(contrib)}, {cmd:r(se)}}contributions and their standard errors{p_end}
{p2col:{cmd:r(c_}{it:name}{cmd:)}, {cmd:r(se_}{it:name}{cmd:)}}the same, one scalar per group{p_end}
{p2col:{cmd:r(change)}, {cmd:r(se_change)}}the change, base minus full{p_end}
{p2col:{cmd:r(b_base)}, {cmd:r(b_full)}}the focal coefficient in each model{p_end}
{p2col:{cmd:r(V)}}covariance matrix of the contributions and the change{p_end}
{p2col:{cmd:r(secant)}}secant allocation (exact; a check){p_end}
{p2col:{cmd:r(alone)}}singletons: each group switched off alone{p_end}
{p2col:{cmd:r(nonadditivity)}}non-additivity: the change minus the sum of {cmd:r(alone)}{p_end}
{p2col:{cmd:r(naive)}}product of coefficients (a shortcut; need not add up){p_end}
{p2col:{cmd:r(wlin)}}weighted linearisation (a shortcut; need not add up){p_end}
{p2col:{cmd:r(check)}}moment-matching check{p_end}
{p2col:{cmd:r(mcse)}}largest Monte Carlo standard error, with {opt permutations()}{p_end}
{p2col:{cmd:r(N)}, {cmd:r(df)}, {cmd:r(level)}}observations, design degrees of freedom, confidence level{p_end}
{p2line}
{p2colreset}{...}
{pstd}Macros: {cmd:r(focal)}, {cmd:r(groups)}, {cmd:r(family)}, {cmd:r(game)}, {cmd:r(vce)}.{p_end}


{marker references}{...}
{title:References}

{phang}Gelbach, J. B. 2016. When do covariates matter? And which ones, and how
much? {it:Journal of Labor Economics} 34: 509-543.

{phang}Henderson, A. Which covariates account for the change? An exact,
order-invariant decomposition of coefficient change in Poisson and other
generalized linear models. Working paper.


{title:Author}

{pstd}Austin Henderson, University of Otago, New Zealand.
austin.henderson@otago.ac.nz. MIT licence.{p_end}

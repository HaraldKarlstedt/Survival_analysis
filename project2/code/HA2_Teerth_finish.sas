/* HOME ASSIGNMENT 2 - GROUP 13 - TEERTH'S CONTRIBUTION
   Run this whole file in SAS Studio. It is independent of Harald's file.
   It completes Step 7 and produces the manager's survival graphs.
   It also checks the proposed ECOG + sex analysis.
   Results must be reviewed before the final report is submitted.

   BEFORE RUNNING: upload reformated_data.csv to the folder below.
   Change this ONE folder line when using another SAS account.
   The same folder receives the results PDF, graphs and CSV tables. */
%let folder=/home/u64648404/sasuser.v94;

ods select all;
ods exclude none;
ods trace off;
ods graphics on;

/* IMPORT AND CHECK THE REFORMATTED DATA (one row per patient).
   Do not use the older two-row-per-patient Monolix file here. */
proc import datafile="&folder/reformated_data.csv"
    out=work.ha2_raw dbms=csv replace;
    getnames=yes;
    guessingrows=max;
run;

data work.ha2 work.ha2_invalid;
    set work.ha2_raw;
    length ecog_group $7;
    sex=upcase(strip(sex));
    if ecog=0 then ecog_group='ECOG 0';
    else if ecog=1 then ecog_group='ECOG 1';
    else if ecog in (2,3) then ecog_group='ECOG 2+';
    /* Explicit indicators: ECOG 0 and female are the reference groups. */
    ecog1=(ecog=1);
    ecog2p=(ecog in (2,3));
    male=(sex='M');
    ecog1_male=ecog1*male;
    ecog2p_male=ecog2p*male;
    label TIME='Follow-up (days)';
    if missing(ID) or missing(TIME) or TIME<=0 or Y not in (0,1)
       or sex not in ('M','F') or missing(ecog_group)
       or nmiss(age,karnoPH,karnoPAT)>0 then output work.ha2_invalid;
    else output work.ha2;
run;

proc sql noprint;
    select count(*) into :n_invalid trimmed from work.ha2_invalid;
    select count(*), count(distinct ID) into :n_patients trimmed,
        :n_ids trimmed from work.ha2;
quit;
%macro check_input;
    %if &n_invalid>0 or &n_patients ne &n_ids or &n_patients=0 %then %do;
        %put ERROR: Check input: invalid records, duplicate patients or no data.;
        %abort cancel;
    %end;
%mend;
%check_input;

/* Save one PDF containing ALL output for Harald to inspect.
   LISTING also saves separate PNG files for the named graphs. */
ods listing gpath="&folder" image_dpi=200;
ods pdf file="&folder/HA2_Teerth_results.pdf" notoc;

title 'Input check: patients, deaths and censored observations';
proc freq data=work.ha2;
    tables ecog_group*Y ecog_group*sex / norow nocol nopercent;
run;

/* MANAGER GRAPH (i): no adjustment, Kaplan-Meier survival.
   This reproduces the type of graph used in Assignment 1. */
ods graphics / reset=index imagename='ha2_unadjusted';
title 'Survival by daily activity group, before accounting for sex';
proc lifetest data=work.ha2 method=km
    plots=survival(cb=hw strata=overlay);
    time TIME*Y(0);
    strata ecog_group;
run;

/* PROPOSED FINAL ANALYSIS FROM HARALD: ECOG GROUP + SEX.
   Keep ECOG in the analysis because it is the question of interest.
   Exact ties handling matches Harald's current script.
   Alpha=0.05, two-sided 95% confidence intervals.
   This is an association study, not evidence that ECOG causes death. */
ods output ParameterEstimates=work.ha2_parameters
    GlobalTests=work.ha2_global FitStatistics=work.ha2_fit;
title 'Proposed final analysis: ECOG group and sex';
proc phreg data=work.ha2;
    model TIME*Y(0)=ecog1 ecog2p male / ties=exact risklimits;
    output out=work.ha2_residuals resmart=martingale;
run;

/* Make a simple effect table. Hazard ratios describe relative
   instantaneous death rates; they are not survival probabilities. */
data work.ha2_effects;
    set work.ha2_parameters;
    length comparison $45;
    if Parameter='ecog1' then comparison='ECOG 1 versus ECOG 0';
    else if Parameter='ecog2p' then comparison='ECOG 2+ versus ECOG 0';
    else if Parameter='male' then comparison='Male versus female';
    HR=exp(Estimate);
    lower95=exp(Estimate-probit(0.975)*StdErr);
    upper95=exp(Estimate+probit(0.975)*StdErr);
    keep comparison HR lower95 upper95 ProbChiSq;
run;
title 'Effects adjusted for the other factor';
proc print data=work.ha2_effects noobs label;
    var comparison HR lower95 upper95 ProbChiSq;
    format HR lower95 upper95 8.3 ProbChiSq pvalue8.4;
run;

/* STEP 5 CHECK: joint ECOG-by-sex interaction (2 degrees of freedom).
   Review the joint test, not just one interaction coefficient.
   Do not automatically keep an interaction because one p-value is small. */
title 'Check whether the ECOG comparison differs between men and women';
proc phreg data=work.ha2;
    model TIME*Y(0)=ecog1 ecog2p male ecog1_male ecog2p_male
        / ties=exact;
    interaction: test ecog1_male=0, ecog2p_male=0;
run;

/* STEP 3/6 CHECK: time interactions MUST be computed inside PHREG.
   A time interaction made in a DATA step would use each person's
   observed endpoint instead of the changing event time in the risk set.
   Joint test for BOTH ECOG indicators; separate test for sex. */
title 'Formal proportional hazards checks in the adjusted analysis';
proc phreg data=work.ha2;
    model TIME*Y(0)=ecog1 ecog2p male td_ecog1 td_ecog2p td_male
        / ties=exact;
    td_ecog1=ecog1*log(TIME);
    td_ecog2p=ecog2p*log(TIME);
    td_male=male*log(TIME);
    ph_ecog: test td_ecog1=0, td_ecog2p=0;
    ph_sex: test td_male=0;
    ph_all: test td_ecog1=0, td_ecog2p=0, td_male=0;
run;

/* STEP 6: reproducible score-process graphs and resampling tests.
   A non-small p-value is not proof that PH holds.
   Review the graphs together with formal tests and subject knowledge.
   These graphs must remain in the SAS-code appendix. */
ods graphics / reset=index imagename='ha2_ph_check';
title 'Graphical proportional hazards checks';
proc phreg data=work.ha2;
    model TIME*Y(0)=ecog1 ecog2p male / ties=exact;
    assess ph / resample=1000 seed=1312026;
run;

/* SENSITIVITY CHECKS: a larger AIC alone does not establish that a
   variable cannot matter for adjustment. Recheck age AFTER adding sex;
   Harald's first age check was before sex was added.
   Investigate functional form in Harald's Step 4 before adding any
   continuous factor to the final specification. These are comparison
   analyses; do not silently substitute them for the proposed final one. */
%macro sensitivity(extra);
    title "Sensitivity analysis: ECOG, sex and &extra";
    proc phreg data=work.ha2;
        model TIME*Y(0)=ecog1 ecog2p male &extra / ties=exact risklimits;
    run;
%mend;
%sensitivity(age);
%sensitivity(karnoPH);
%sensitivity(karnoPAT);

/* STEP 7a: generalized R-square based on the likelihood ratio.
   SAS Usage Note 24441: R2 = 1 - exp(-LR/n), n = all patients.
   Do NOT interpret this as the percentage of survival explained,
   and do NOT use it alone as evidence that the analysis is adequate. */
data work.ha2_rsquare;
    set work.ha2_global;
    if index(upcase(Test),'LIKELIHOOD')>0;
    n=&n_patients;
    likelihood_ratio=ChiSq;
    generalized_R2=1-exp(-likelihood_ratio/n);
    keep n likelihood_ratio generalized_R2;
run;
title 'Step 7: generalized R-square';
proc print data=work.ha2_rsquare noobs;
    format generalized_R2 8.4;
run;

/* STEP 7b: Cox-Snell residual = event indicator - martingale residual.
   Keep the original censoring indicator. Under adequate calibration,
   cumulative hazard of these residuals should be near the 45-degree line.
   Tail departures can be noisy because few patients remain observed. */
data work.ha2_coxsnell;
    set work.ha2_residuals;
    coxsnell=Y-martingale;
    /* Only correct tiny floating-point errors, not genuine bad values. */
    if -1e-10<coxsnell and coxsnell<0 then coxsnell=0;
run;
proc lifetest data=work.ha2_coxsnell method=km
    outsurv=work.ha2_cs_survival noprint;
    time coxsnell*Y(0);
run;
data work.ha2_cs_plot;
    set work.ha2_cs_survival;
    if Survival>0 and not missing(coxsnell);
    cumulative_hazard=-log(Survival);
run;
ods graphics / reset=index imagename='ha2_coxsnell';
title 'Step 7: Cox-Snell residual check';
proc sgplot data=work.ha2_cs_plot aspect=1;
    step x=coxsnell y=cumulative_hazard / name='observed'
        legendlabel='Residual cumulative hazard';
    lineparm x=0 y=0 slope=1 / name='ideal' lineattrs=(pattern=dash)
        legendlabel='Reference: y = x';
    xaxis label='Cox-Snell residual';
    yaxis label='Cumulative hazard of residuals';
    keylegend 'observed' 'ideal';
run;

/* MANAGER GRAPH (ii): hypothetical patients with the SAME sex,
   but different ECOG groups. Show both sexes in separate panels.
   These are conditional curves, not population-standardized averages.
   Age and the scores are absent from this proposed final specification. */
data work.ha2_profiles;
    length ecog_group $7 sex $1;
    do male=0 to 1;
        if male=0 then sex='F'; else sex='M';
        do group_number=0 to 2;
            ecog1=(group_number=1);
            ecog2p=(group_number=2);
            if group_number=0 then ecog_group='ECOG 0';
            else if group_number=1 then ecog_group='ECOG 1';
            else ecog_group='ECOG 2+';
            output;
        end;
    end;
    drop group_number;
run;
title 'Generate survival for the six hypothetical patient profiles';
proc phreg data=work.ha2 noprint;
    model TIME*Y(0)=ecog1 ecog2p male / ties=exact;
    baseline covariates=work.ha2_profiles out=work.ha2_adjusted
        survival=survival lower=lower95 upper=upper95 / cltype=loglog;
run;
proc sort data=work.ha2_adjusted;
    by sex ecog_group TIME;
run;
ods graphics / reset=index imagename='ha2_adjusted';
title 'Survival for hypothetical women and men in each activity group';
proc sgpanel data=work.ha2_adjusted;
    panelby sex / columns=2 novarname;
    step x=TIME y=survival / group=ecog_group;
    colaxis label='Follow-up (days)';
    rowaxis label='Probability of surviving beyond this time' min=0 max=1;
run;

/* EXPORT THE NUMERICAL OUTPUTS. No hand-entered results are used. */
%macro export_table(ds,name);
    proc export data=&ds outfile="&folder/&name..csv" dbms=csv replace;
    run;
%mend;
%export_table(work.ha2_effects,ha2_effects);
%export_table(work.ha2_rsquare,ha2_rsquare);
%export_table(work.ha2_adjusted,ha2_adjusted);
%export_table(work.ha2_cs_plot,ha2_coxsnell);

/* Keep these diagnostics and R-square in the code appendix, rather
   than explaining technical procedures to the hospital manager.
   If interactions, PH checks or sensitivity checks change the final
   analysis, regenerate ALL final tables, residuals and survival curves.

   AI statement for the group to adapt honestly:
   ChatGPT helped review SAS code, draft additional SAS analyses and
   prepare wording. Statistical calculations and graphs are produced
   in SAS. The group checked and interpreted the final SAS output. */
title;
ods pdf close;
ods listing close;

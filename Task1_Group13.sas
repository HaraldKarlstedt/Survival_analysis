/* Home Assignment 1 - Task 1
   Group 13
   NCCTG lung cancer data */


/* STEP 1: Import the data
   The file contains comma-separated values,
   even though its name ends in .xls. */

proc import
    datafile="/home/u64648404/sasuser.v94/reformated_data.csv"
    out=work.lung_raw
    dbms=csv
    replace;
    getnames=yes;
    guessingrows=max;
run;


/* STEP 2: Create the three ECOG groups.
   The reformatted data already has one row per patient.
   Y = 0 means censored.
   Y = 1 means death was observed. */
data work.lung_task1;
    set work.lung_raw;

    length ecog_group $7;

    /* Create three ECOG groups */
    if ecog = 0 then ecog_group = "ECOG 0";
    else if ecog = 1 then ecog_group = "ECOG 1";
    else if ecog in (2, 3) then ecog_group = "ECOG 2+";

    /* Exclude patients without a valid ECOG group */
    else delete;

    label TIME = "Follow-up time (days)"
          ecog_group = "ECOG group";
run;


/* STEP 3: Check the group sizes and outcomes */

title "Patient counts by ECOG group and outcome";

proc freq data=work.lung_task1;
    tables ecog_group*Y / missing norow nocol nopercent;
run;

title;


/* TASK 1(i): Estimate and plot survival
   Use Kaplan-Meier curves.
   Show all three groups in one graph.
   Include 95% Hall-Wellner confidence bands.

   TASK 1(ii): Compare the groups
   Use one overall log-rank test.
   We will interpret it at significance level 0.05. */

ods graphics on;

/* Save the quartile estimates for Task 1(iii) */
ods output Quartiles=work.task1_quartiles;

title "Task 1(i): Survival by ECOG group";
title2 "Task 1(ii): Overall log-rank test";

proc lifetest data=work.lung_task1
    method=km
    alpha=0.05
    alphaqt=0.05
    conftype=loglog
    plots=survival(cb=hw strata=overlay);

    /* Tell SAS which observations are censored */
    time TIME*Y(0);

    /* Estimate separate curves and compare the groups */
    strata ecog_group / test=logrank;
run;

title;
title2;


/* TASK 1(iii): Present median survival
   Percent = 50 selects the median.
   Show the median and its 95% confidence interval
   for each group in one table. */

title "Task 1(iii): Median survival by ECOG group";

proc print data=work.task1_quartiles noobs label;
    where Percent = 50;

    var ecog_group Estimate LowerLimit UpperLimit;

    label ecog_group = "ECOG group"
          Estimate = "Median survival (days)"
          LowerLimit = "Lower 95% confidence limit"
          UpperLimit = "Upper 95% confidence limit";

    format Estimate LowerLimit UpperLimit 8.0;
run;

title;
/* Home Assignment 1 - Task 1
   Group 13
   NCCTG lung cancer data */
/*We save all outputs to a file Outputs.rtf on the local branch*/


options orientation=landscape /* Choose landscape or portrait */
rightmargin = 0.5 cm /* Choose margins to fit your output */
leftmargin = 1.5 cm;
title 'Outputs';
ods rtf file ="/home/u64647140/project1/Outputs.rtf";


/* STEP 1: Import the data
   The file contains comma-separated values,
   even though its name ends in .xls. */

proc import
    datafile="/home/u64647140/project1/reformated_data.csv"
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

    label TIME = "Follow-up time (days)"
          ecog_group = "ECOG group";
run;


/* STEP 3: Check the group sizes and outcomes */

title "Patient counts by ECOG group and outcome";

proc freq data=work.lung_task1;
    tables ecog_group*Y / missing norow nocol nopercent;
run;


title;

/*STEP 4: produce censoring pattern plot using SAS examples code*/
/*create censoring format */
proc format;
value cens /* Creating a format named “cens” */
1='Not censored' /* Adjust the values to your censoring/event variable */
0='Censored'
other = 'Unknown';
run;


ods graphics / reset attrpriority=none;
/* Need to override the built-in attributes in proc sgplot */

proc sgplot data=work.lung_task1;
styleattrs /* Without statement above these changes would have no effect */
datasymbols=(plus circle)
datacolors=(black red);
scatter x=TIME y=ecog_group /group=Y jitter;
xaxis label= "Survival times (days from study start)"; /*Adjust label*/
yaxis integer label="ECOG group" min=-0.2 max=1.2; /*Adjust label*/
/*"Integer" ensures that no tick marks are shown between the group values*/
/*"min" and “max” adds some space below and above the symbols */
format Y cens.; /* Format “cens.” is constructed in section 2.6 */
label Y="00"x; /* Remove the label “censored” from x axis legend */
run;

/* TASK 1(i): Estimate and plot survival
   Use Kaplan-Meier curves.
   Show all three groups in one graph.
   Include 95% Hall-Wellner confidence bands.

   TASK 1(ii): Compare the groups
   Use one overall log-rank test.
   We will interpret it at significance level 0.05. */

ods graphics on;

/* Save the quartile estimates for Task 1(iii) and K-M estimates for plotting hazard function*/
ods output Quartiles=work.task1_quartiles;

title "Task 1(i): Survival by ECOG group";
title2 "Task 1(ii): Overall log-rank test";

proc lifetest data=work.lung_task1
    method=km
    alpha=0.05
    alphaqt=0.05
    conftype=loglog
    plots=survival(cb=hw strata=overlay)
    outsurv=survival_data;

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

/*Task 2: plot estimated cumulaitve hazards across groups

/*Step 1: Create new column for cumulative hazard 
for plotting purposes (want to show censored observations), duplicate this column for censored observations*/
data Cumulative_hazards;
	set survival_data;
	Hazard = -log(SURVIVAL);
	if _Censor_ = 1 then Hazard_censored = Hazard;
run;

/*Step 2: Plot cumulative Hazards. Mark censored observations with +*/
proc sgplot data = cumulative_hazards;
	step x = TIME y = Hazard / group = ecog_group lineattrs = (pattern = solid);
	scatter x = TIME y = Hazard_censored / group = ecog_group markerattrs=(symbol = plus);
	yaxis label = "Cumulative Hazard"; 
run;


/*Task 4:

/* Step 1 : Check censoring within each ECOG group by sex */

proc freq data=work.lung_task1;
    tables sex*ecog_group*Y / nocol nopercent;
run;



/* Step 2 : Sort the dataset by sex */

proc sort data=work.lung_task1;
    by sex;
run;



/* Step 3: Nelson-Aalen survival curves within each sex */

proc lifetest data=work.lung_task1
  nelson method =breslow
  plots=survival(strata=overlay);
  by sex;
  time TIME*Y(0);
  strata ecog_group / test=logrank;
run;  
  
  
  
  

/* Step 4 : Stratified log-rank test */

proc lifetest data=work.lung_task1 plots=none;
    time TIME*Y(0);
    strata sex / group=ecog_group test=logrank;
run;

ods rtf close;

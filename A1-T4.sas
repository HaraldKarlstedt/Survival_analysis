/* Step 1 : Import the dataset  */

proc import
    datafile="/home/u64647083/reformated_data.csv"
    out=work.lung_raw
    dbms=csv
    replace;
    getnames=yes;
    guessingrows=max;
run;


/* Step 2 : Create the three ECOG groups */

data work.lung_task1;
    set work.lung_raw;

    length ecog_group $7;

    if ecog = 0 then ecog_group = "ECOG 0";
    else if ecog = 1 then ecog_group = "ECOG 1";
    else if ecog in (2, 3) then ecog_group = "ECOG 2+";
    else delete;

    label TIME = "Follow-up time (days)"
          ecog_group = "ECOG group";
run;


/* Step 3 : Check censoring within each ECOG group by sex */

proc freq data=work.lung_task1;
    tables sex*ecog_group*Y / nocol nopercent;
run;



/* Step 4 : Sort the dataset by sex */

proc sort data=work.lung_task1;
    by sex;
run;



/* Step 5: Nelson-Aalen survival curves within each sex */

proc lifetest data=work.lung_task1
  nelson method =breslow
  plots=survival(strata=overlay);
  by sex;
  time TIME*Y(0);
  strata ecog_group / test=logrank;
run;  
  
  
  
  

/* Step 6 : Stratified log-rank test */

proc lifetest data=work.lung_task1 plots=none;
    time TIME*Y(0);
    strata sex / group=ecog_group test=logrank;
run;



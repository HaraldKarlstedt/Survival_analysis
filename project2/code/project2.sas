
proc import
    datafile="/home/u64647140/project2/reformated_data.csv"
    out=lung
    dbms=csv
    replace;
    getnames=yes;
    guessingrows=max;
run;

data lung;
    set lung;

    length ecog_group $7;

    /* Create three ECOG groups */
    if ecog = 0 then ecog_group = "ECOG 0";
    else if ecog = 1 then ecog_group = "ECOG 1";
    else if ecog in (2, 3) then ecog_group = "ECOG 2+";

    label TIME = "Follow-up time (days)"
          ecog_group = "ECOG group";
run;

/*Part 1, descriptive statistics*/

/*summary statistics for age by ecog group */
proc means data = lung N Mean STD Q1 median Q3 min max;
	var age;
	class ecog_group;
run;

/*box plot for age by egog_croup */
proc sgplot data = lung;
	title "age by ecog group";
	vbox age / category = ecog_group;
run;
title;

/*contingency table for sex by ecog_group, chi^2 test of independence*/
proc freq data = lung;
	table sex * ecog_group / norow nocol nopercent chisq;
run;
/*fails to reject H0 independence with pearson chi2 */

/*Stacked bar chart for frequency of observations grouped by ecog group and stratified by sex*/
proc sgplot data = lung;
	vbar ecog_group / group = sex groupdisplay=stack;
run;

/*summary statistics for physician-assesed karnofsky by ecog group */
proc means data = lung N Mean STD Q1 median Q3 min max;
	var karnoPH;
	class ecog_group;
run;

/*box plot for physician-assesed karnofsky by egog_croup */
proc sgplot data = lung;
	title "physician-assesed karnofsky score by ecog group";
	vbox karnoPH / category = ecog_group;
run;
title;

/*summary statistics for patient-assesed karnofsky by ecog_group */ 
proc means data = lung N Mean STD Q1 median Q3 min max;
	var karnoPAT;
	class ecog_group;
run;

/*box plot for patient-assesed karnosky by egog_croup */
proc sgplot data = lung;
	title "patient-assesed karnofsky score by ecog group";
	vbox karnoPAT / category = ecog_group;
run;
title;


/*After descriptive analysis, all potential covariates indicate association with grouping variable*/
/*As of now, all are considered potential confounders.*/

/*Part 2 We investigate relationships closer, in particular colinearity */

/*Scatter for continuous covariates (we treat karnofsky scores as continuous) */

/*scatter for age vs physician-assesed Karnofsky score*/
proc sgplot data = lung;
	title "scatter plot of age vs physician-assesed karnofsky score";
	scatter x = age y = karnoPH/ jitter;
	reg x = age y = KarnoPH; /*linear regression for relationship */
	xaxis label="age (years)";
	yaxis label="physician-assesed Karnofsky score";
run;
/*slight negative linear trend in plot

/*scatter for age vs patient-assesed Karnofsky score*/
proc sgplot data = lung;
	title "scatter plot of age vs patient-assesed karnofsky score";
	scatter x = age y = karnoPAT/ jitter;
	reg x = age y = KarnoPAT; /*linear regression for relationship */
	xaxis label="age (years)";
	yaxis label="patient-assesed Karnofsky score";
run;
/*slight negative linear trend in plot*/

/*scatter for patient vs physician assesed Karnofsky score*/
proc sgplot data = lung;
	title "scatter plot of patient vs patient-assesed karnofsky score";
	scatter x = karnoPAT y = karnoPh/ jitter;
	reg x = karnoPAT y = karnoPH; /*linear regression for relationship */
	xaxis label="patient-assesed Karnofsky score (years)";
	yaxis label="physician-assesed Karnofsky score";
run;
/*strong positive linear trend in plot*/

/*Pearson correlation matrix*/
ods trace on;
ods select SpearmanCorr;
proc corr data = lung pearson spearman;
	var age karnoPAT karnoPH;
run;
/* rho = 0.51 for patient vs physician assesed karnofsky score. Others not worrying*/
/*we keep this in mind for further analysis in case both karnofsky metrics selected to our model*/

/*Part 3: investigate PH assumption by formal test for all univariate models*/

/*Create explicit dummies for categorical potential covariates
 treating ecog0 and female as baseline*/
data lung;
	set lung;
	ecog1 = (ecog = 1);
	ecog2p = (ecog in (2,3));
	male = (sex = "M");
run;

/*test univarate PH for ecog group*/
proc phreg data = lung;
	model time * Y(0) = ecog1 lntEcog1 ecog2p lntEcog2p /ties = exact;
	lntEcog1 = log(time)*ecog1;
	lntEcog2p = log(time)*ecog2p;
	test lntEcog1 = lntEcog2p = 0;
run;
	
/*for test of PH, chi2 1.7803 p 0.4106, H_0:Ph not rejected at 5% level.
Find no evidence to disprove assumption of proportional hazards */

/*test univariate PH for age */
proc phreg data = lung;
	model time * Y(0) = age lntAge /ties = exact;
	lntAge = log(time)*age;
run;
/*for test of PH, chi2 3.8140 p 0.0508, H_0 PH not rejected at 5% level (barely).
Find no evidence to disprove assumption of proportional hazards.*/

/*test univariat PH for sex */
proc phreg data = lung;
	model time * Y(0) = male lntMale /ties = exact;
	lntMale = log(time)*male;
run;
/*for test of PH, chi2 2.4617 p 0.1166, H_0 of PH not rejected at 5% level.
Find no evidence to disprove assumption of proportional hazards.*/

/*test univariate PH for patient-assesed karnofsky score*/
proc phreg data = lung;
	model time * Y(0) = karnoPAT lntKarno / ties = exact;
	lntKarno = log(time)*karnoPAT;
run;
/*for test of PH, chi2 0.8677 p 0.3516, H_0 of PH not rejected at 5% level.
Find no evidence to disprove assumption of proportional hazards. */

/*test univariate PH for physician-assessed karnofsky score */
proc phreg data = lung;
	model time * Y(0) = karnoPH lntKarno /ties = exact;
	lntKarno = log(time)*karnoPH;
run;
/*for test of PH, chi2 2.6793 p 0.1017, H_0 of PH not rejected at 5% level.
Find no evidence to disprove assumption of proportional hazards.

/*Part 4: investigate functional form for continuous covariates */
/*For this analysis we treat age and the two karnofsky metrics as continuous.*/
/*We include ecog group in baseline model for this investigation */

/*Martingale residual plot for age */

proc phreg data=lung noprint;
	class ecog_group(ref = "ECOG 0");
	model time*Y(0)= ecog_group /ties=exact;
	output out = martingale resmart=mgale;
run;

/*plot with range of smoothing 0.5, 0.6, 0.7 */
proc loess data=martingale;
	model mgale = age / smooth=0.5 0.6 0.7 direct; /* myvar = covariate of interest*/
	label myvar = "Martingale residuals of age";
	ods output OutputStatistics=martplot;
run;
/*no clear trends at any level of smoothing. No transformation needed */

/*Martingal residual plot for patient-assessed karnofsky score */

proc loess data=martingale;
	model mgale = karnoPAT / smooth=0.5 0.6 0.7 direct; /* myvar = covariate of interest*/
	label myvar = "Martingale residuals of patient-assessed karnofsky score";
	ods output OutputStatistics=martplot;
run;
/*No clear trends at any level of smoothing. No transformation needed */

/*Martingale residual plot for physsician-assesed karnofsky score */

proc loess data=martingale;
	model mgale = karnoPH / smooth=0.5 0.6 0.7 direct; /* myvar = covariate of interest*/
	label myvar = "Martingale residuals of physsician-assesed karnofsky score";
	ods output OutputStatistics=martplot;
run;

/*No clear trends at any level of smoothing. No transformation needed */

/*Part 5, fit model.
Model is selected by forwards selection ranking by AICc. baseline model includes only ecog group*/

/*fit inital cox model */
proc phreg data = lung;
	class ecog_group(ref = "ECOG 0");
	model  time*Y(0) = ecog_group /ties = exact;
run;
/*model converges */
/*global test for all coeffs 0 LR chi2 17.2211, p 0.0002 rejected*/
/*ecog_group significant. */
/*for estimated parameters, only ecog_2 significantly different from baseline (chi^2 17.2657, p<0.0001)*/
/*for ecog 1 (chi^2 3.6377	p 0.0565)  */
/*AIC = 1448.933, n = 228, k = 2 so AICc = 1448.98633 */

/*current model: ecog_group */

/*fit model including age */
proc phreg data = lung;
	class ecog_group(ref = "ECOG 0");
	model time * Y(0) = ecog_group age /ties = exact;
run;
/*Model converges */
/*AIC 1449.566 > 1448.98633, so AICc increases. */
/*local test for age coeff as 0: chi^2 1.3483 p 0.2456 failed to reject*/
/*age is not added to model*/

/*current model ecog_group*/
/*current rejected age*/

/*fit model including sex */
proc phreg data = lung;
	class ecog_group(ref = "ECOG 0");
	model time * Y(0) = ecog_group male /ties = exact;
run;
/*model converges */
/*AIC 1439.226 n = 228, k = 3 so AICc = 1439.333, decreases.*/
/*local test for sex coeff as 0: chi^2 11.0896 p 0.0009 rejected*/
/*sex included in model */

/*current model ecog_group sex */
/*current rejected age */

/*fit model including physician assesed karnofsky score */

proc phreg data = lung;
	class ecog_group(ref = "ECOG 0");
	model time * Y(0) = ecog_group male karnoPH /ties = exact;
run;
/*model converges*/
/*AIC 1440.162 < AICc so AICc increases.*/
/*local test for karnoPH coeff as 0: chi^2 1.0395 p0.3079 failed to reject */
/*KarnoPH not included in model */

/*current model ecog_group sex */
/*current rejected age karnoPH

/*fit model including patient assesed karnofsky score */
proc phreg data = lung;
	class ecog_group(ref = "ECOG 0");
	model time * Y(0) = ecog_group male karnoPAT / ties = exact;
run;
/*AIC = 1439.492 < AICc so AICc increases compared to previous mode with AICc 1439.333*/
/*local test for karnoPat coeff as 0: chi^2 1.7541	p 0.1854 failed to reject*/
/*karnoPAT not included in model*/

/*current model ecog_group sex */
/*current rejected age karnoPAT karnoPH */

/*test multiplicative interaction between covariates*/
proc phreg data = lung;
	class ecog_group(ref = "ECOG 0") sex(ref = "F");
	model time * Y(0) = ecog_group male male*ecog_group / ties = exact;
run;
*/AIC = 1442.728 < AICc so AICc increases compared to previous model with AICc 1439.333*/
	
/*Potential confounding variable: sex.
Investigate PH for sex and ecog when correcting for the other: */

/*formal test of PH for ecog variable*/
proc phreg data = lung;
	class sex(ref="F");
	model time * Y(0) = ecog1 lntEcog1 ecog2p lntEcog2p sex /ties = exact;
	lntEcog1 = log(time)*ecog1;
	lntEcog2p = log(time)*ecog2p;
	test lntEcog1 = lntEcog2p = 0;
run;

/*test for H_0: PH yeilds chi2 2.8334 p 0.2425. H_0 not rejected at 5% significance level.
Find no evidence against assumption of proportional hazards when correcting for sex*/


/*formal test of PH for sex variable */
proc phreg data = lung;
	class ecog_group(ref = "ECOG 0");
	model time *Y(0) = male lntMale ecog_group/ties = exact;
	lntMale = log(time)*male;
run;
/*test for coeff of lntMale being zero yeilds chi2 2.3898 p 0.1221*/
/*find no evidence to reject assumption of proportional hazards when correcting for ecog group*/ 

/*Step 6

/*Our data set is small enough that asses ph can be used. We preffer this method for assessing the assumption 
of proportional hazards since it provides both a graphical check as well as a formal test.
It is generally considered to perform well */

proc phreg data = lung;
	class ecog_group(ref = "ECOG 0") sex(ref = "F");
	model time*Y(0) = ecog_group sex /ties = exact;
	assess ph /resample;
run;
/*Observed paths look like brownian bridges for all covariates and
do not noticibly stick out visually from simulated paths, indicating proportional
hazards holds for all covariates. P values obtained from the formal tests are:
p 0.5320 Ecog group 1
p 0.1510 Ecog group 2
p 0.2540 Sex */
/*Both formal and graphical results indicate that the proportional 
hazards assumption holds for all covariates */

/*Our final model then models hazard rates dependent on ecog grouping with only sex as confounding
variable */


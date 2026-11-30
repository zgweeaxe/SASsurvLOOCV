options obs=100; /* cap input rows for the captured run */
/* sample data standing in for the study's survival and factor tables */
libname analysis ".";
data analysis.surv;
 input patid time cens @@;
 datalines;
1 5 1 2 8 1 3 12 0 4 3 1
;
run;
data analysis.factors;
 input patid a1 a2 a3 a4 @@;
 datalines;
1 2.1 3.4 1.0 0.5 2 1.2 2.2 2.5 1.1 3 0.8 1.9 3.1 2.0 4 3.3 4.1 0.4 0.9
;
run;

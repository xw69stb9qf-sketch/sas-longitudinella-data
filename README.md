# sas-longitudinella-data
data data_wide;
    set data;
    array a_values[4] a1-a4;
    array m_values[4] m1-m4;
    array mz_values[4] mz1-mz4;
    array time_values[4] time1-time4;
    do i = 1 to 4;
        a   = a_values[i];
        m   = m_values[i];
        mz  = mz_values[i];
        time = time_values[i];
        output;
    end;
    drop i a1-a4 m1-m4 mz1-mz4 time1-time4;
run;

proc sgplot data=data_wide;
    scatter x=a y=m / group=id;
    xaxis label='Ålder (månader)';
    yaxis label='PIAT Math-poäng';
run;

proc sgplot data=data_wide;
    scatter x=a y=m / group=id markerattrs=(symbol=circlefilled);
    series x=a y=m / group=id lineattrs=(pattern=solid);
    xaxis label='Ålder (månader)';
    yaxis label='PIAT Math-poäng';
run;

data data_wide;
    set data_wide;
    age10 = (a - 120)/12;
    age10sq = age10*age10;
run;

proc mixed data=data_wide method=reml covtest;
    class id;
    model m = age10 age10sq / solution;
    random intercept age10 / subject=id type=un;
run;

proc means data=data_wide noprint;
    var birthorder birthyear agemom;
    output out=means mean=mbirthorder mbirthyear magemom;
run;

data data_wide;
    if _n_ = 1 then set means;
    set data_wide;
    birthorder_c = birthorder - mbirthorder;
    birthyear_c  = birthyear  - mbirthyear;
    agemom_c     = agemom     - magemom;
run;

proc mixed data=data_wide method=reml covtest;
    class id race sex;
    model m = age10 age10sq race sex birthorder_c birthyear_c agemom_c / solution;
    random intercept age10 / subject=id type=un;
run;

proc mixed data=data_wide method=reml covtest;
    class id race sex;
    model m = age10 age10sq race birthorder_c birthyear_c agemom_c / solution;
    random intercept age10 / subject=id type=un;
run;

proc mixed data=data_wide method=reml covtest;
    class id race sex;
    model m = age10 age10sq race birthorder_c birthyear_c / solution;
    random intercept age10 / subject=id type=un;
run;

proc mixed data=data_wide method=reml covtest;
    class id race time;
    model m = age10 age10sq race birthorder_c birthyear_c / solution;
    random intercept age10 / subject=id type=un;
    repeated time / subject=id type=cs;
run;

proc mixed data=data_wide method=reml covtest;
    class id race time;
    model m = age10 age10sq race birthorder_c birthyear_c / solution;
    random intercept age10 / subject=id type=un;
    repeated time / subject=id type=ar(1);
run;

proc mixed data=data_wide method=reml plots=studentpanel;
    class id race time;
    model m = age10 age10sq race birthorder_c birthyear_c;
    random intercept age10 / subject=id type=un;
    repeated time / subject=id type=ar(1);
run;

proc calis data=data method=ml;
    lineqs
        m1 = 0. * Intercept + f_int + e1,
        m2 = 0. * Intercept + f_int + 1 * f_slope + e2,
        m3 = 0. * Intercept + f_int + 2 * f_slope + e3,
        m4 = 0. * Intercept + f_int + 3 * f_slope + e4;
    variance
        f_int f_slope,
        e1-e4;
    mean
        f_int f_slope;
    cov
        f_int f_slope;
run;

proc calis data=data method=ml;
    lineqs
        m1 = 0.*Intercept + f_int + 0*f_slope + 0*f_quad + e1,
        m2 = 0.*Intercept + f_int + 1*f_slope + 1*f_quad + e2,
        m3 = 0.*Intercept + f_int + 2*f_slope + 4*f_quad + e3,
        m4 = 0.*Intercept + f_int + 3*f_slope + 9*f_quad + e4;
    variance
        f_int f_slope f_quad,
        e1-e4 = ve;
    mean
        f_int f_slope f_quad;
    cov
        f_int f_slope,
        f_int f_quad,
        f_slope f_quad;
run;

proc means data=data noprint;
    var birthorder birthyear;
    output out=means2 mean=mbirthorder mbirthyear;
run;

data data;
    if _n_=1 then set means2;
    set data;
    birthorder_c = birthorder - mbirthorder;
    birthyear_c  = birthyear  - mbirthyear;
run;

data data;
    set data;
    race1 = (race=1); /* Hispanic */
    race2 = (race=2); /* Black */
    /* referenskategori = race=3 (non-Hispanic non-Black) */
run;

title "Latent Growth Curve: Quadratic model med bakgrundsvariabler";
proc calis data=data method=ml;
    var m1 m2 m3 m4 race1 race2 birthorder_c birthyear_c;
    lineqs
        m1 = 1.0*F_INT + 0.0*F_LIN + 0.0*F_QUAD + E1,
        m2 = 1.0*F_INT + 1.0*F_LIN + 1.0*F_QUAD + E2,
        m3 = 1.0*F_INT + 2.0*F_LIN + 4.0*F_QUAD + E3,
        m4 = 1.0*F_INT + 3.0*F_LIN + 9.0*F_QUAD + E4,
        F_INT = b0*Intercept + b1*race1 + b2*race2 + b3*birthorder_c + b4*birthyear_c + D1,
        F_LIN = c0*Intercept + c1*race1 + c2*race2 + c3*birthorder_c + c4*birthyear_c + D2,
        F_QUAD = d0*Intercept + d1*race1 + d2*race2 + d3*birthorder_c + d4*birthyear_c + D3;
    std
        D1-D3 = ZETA1-ZETA3,
        E1-E4 = 4*ERR;
    cov
        D1 D2 = ZETA21,
        D1 D3 = ZETA31,
        D2 D3 = ZETA32;
run;

title "Quadratic LGC - bakgrund bara på intercept";
proc calis data=data method=ml;
    var m1 m2 m3 m4 race1 race2 birthorder_c birthyear_c;
    lineqs
        m1 = 1.0*F_INT + 0.0*F_LIN + 0.0*F_QUAD + E1,
        m2 = 1.0*F_INT + 1.0*F_LIN + 1.0*F_QUAD + E2,
        m3 = 1.0*F_INT + 2.0*F_LIN + 4.0*F_QUAD + E3,
        m4 = 1.0*F_INT + 3.0*F_LIN + 9.0*F_QUAD + E4,
        F_INT = b0*Intercept + b1*race1 + b2*race2 + b3*birthorder_c + b4*birthyear_c + D1,
        F_LIN = c0*Intercept + D2,
        F_QUAD = d0*Intercept + D3;
    std
        D1-D3 = ZETA1-ZETA3,
        E1-E4 = 4*ERR;
    cov
        D1 D2 = ZETA21,
        D1 D3 = ZETA31,
        D2 D3 = ZETA32;
run;

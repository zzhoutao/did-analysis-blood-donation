
*=====descriptive analysis=====*
clear
use "E:\Blood donation\DiD\data_province.dta"
log using $logfiles\blood_descriptive_analysis.log, replace
*intervention group
keep if treat==1
save "E:\Blood donation\DiD\data_intervention.dta",replace
logout, save (tab1_A) word  replace: ///
	tabstat  GDP population student   , ///
	by (year ) stats (n mean sd) format (%10.3f) column(stats)
*control group	
clear
use "E:\Blood donation\DiD\data_province.dta"
keep if treat==0
save "E:\Blood donation\DiD\data_control.dta",replace
logout, save (tab1_A) word  replace: ///
	tabstat  GDP population student     , ///
	by (year) stats (n mean sd ) format (%10.3f) column(stats)
*ttest	
clear
use "E:\Blood donation\DiD\data_province.dta" 
	 ttest GDP if year==2012,by(treat)
	 ttest GDP if year==2013,by(treat)
	 	 ttest GDP if year==2014,by(treat)
		 	 ttest GDP if year==2015,by(treat)
			 	 ttest GDP if year==2016,by(treat)
				 	 ttest GDP if year==2017,by(treat)
					 		 ttest GDP if year==2018,by(treat)
					 		 ttest GDP ,by(treat)
	 ttest population if year==2012,by(treat)
	 ttest population if year==2013,by(treat)
	 	 ttest population if year==2014,by(treat)
		 	 ttest population if year==2015,by(treat)
			 	 ttest population if year==2016,by(treat)
				 	 ttest population if year==2017,by(treat)
					 		 ttest population if year==2018,by(treat)
					 		 ttest population ,by(treat)
	 	 ttest student if year==2012,by(treat)
	 ttest student if year==2013,by(treat)
	 	 ttest student if year==2014,by(treat)
		 	 ttest student if year==2015,by(treat)
			 	 ttest student if year==2016,by(treat)
				 	 ttest student if year==2017,by(treat)
					 		 ttest student if year==2018,by(treat)
					 		 ttest student ,by(treat)

*=====Parallel trend=====*
gen relative_year=year-treat_year if D==1
xtset province year
bysort year D: egen mean_sp = mean(sum_pop)
bysort year D: egen mean_tp = mean(tbl_pop)
bysort year D: egen mean_er = mean(eli_rate)

twoway line mean_sp year if D == 1, sort || ///
line mean_sp year if D == 0, sort lpattern(dash) ///
legend(label(1 "Control") label(2 "Treated")) ///
xline(2014)
twoway line mean_tp year if D == 1, sort || ///
line mean_tp year if D == 0, sort lpattern(dash) ///
legend(label(1 "Control") label(2 "Treated")) ///
xline(2014)
twoway line mean_er year if D == 1, sort || ///
line mean_er year if D == 0, sort lpattern(dash) ///
legend(label(1 "Control") label(2 "Treated")) ///
xline(2014)

*=====DiD analysis & alternative estimators=====*
*********Sun & Abraham
clear
use "E:\Blood donation\DiD\data_province.dta" 
gen K = year-treat_year
gen controlcohort = D==0
 forvalues l = 0/4 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event
 *Total count of blood donations
 eventstudyinteract ln_sum L*event F*event ,vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort) covariates(lnGDP lnpop lnstudent)
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Total count of blood donations")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sat_b = e(b_iw) // storing the estimates for later
matrix sat_v = e(V_iw)
*Count of whole blood donations
  eventstudyinteract lntbl_pop L*event F*event, vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort) covariates(lnGDP lnpop lnstudent)   
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Count of whole blood donations")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix saw_b = e(b_iw) // storing the estimates for later
matrix saw_v = e(V_iw)
*Blood donor eligibility
  eventstudyinteract eli_rate L*event F*event, vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort) covariates(lnGDP lnpop lnstudent)   
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Blood donor eligibility")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sae_b = e(b_iw) // storing the estimates for later
matrix sae_v = e(V_iw)

**********Borusyak
replace treat_year=. if treat_year==0
*Total count of blood donations
did_imputation ln_sum province year treat_year, controls(lnGDP lnpop lnstudent) allhorizons pretrends(5)  autosample minn(0) tol(5) maxit(100)
event_plot, default_look
estimates store bort
*Count of whole blood donations
did_imputation lntbl_pop province year treat_year, controls(lnGDP lnpop lnstudent) allhorizons pretrends(5)  autosample minn(0) tol(5) maxit(100)
event_plot, default_look
estimates store borw
*Blood donor eligibility
did_imputation eli_rate province year treat_year, controls(lnGDP lnpop lnstudent) allhorizons pretrends(5)  autosample minn(0) tol(5) maxit(100)
event_plot, default_look
estimates store bore
 
************Callaway & SantAnna
replace treat_year=0 if treat_year==.
 *Total count of blood donations
csdid ln_sum, cov(lnpop lnGDP lnstudent) ivar(province) time(year) gvar(treat_year) method(dripw)  notyet
estat event, window (-5 4)  estore(cst) //
csdid_plot, style(rcap) title (Total count of blood donors) 
estat pretrend
*Count of whole blood donations
csdid lntbl_pop, cov(lnpop lnGDP lnstudent) ivar(province) time(year) gvar(treat_year) method(dripw)   notyet 
estat event, window (-5 4)  estore(csw) //
csdid_plot, style(rcap) title (Count of whole blood donors) 
estat pretrend
*Blood donor eligibility
csdid eli_rate, cov(lnpop lnGDP lnstudent) ivar (province) time(year) gvar (treat_year) method(dripw )   notyet 
estat event, window (-5 4)  estore(cse) // 
csdid_plot, style(rcap ) title (Blood donor eligibility rate)
estat pretrend

*********graph output
 *Total count of blood donations
event_plot  bort cst  sat_b#sat_v , ///
 stub_lag( tau#  Tp#  L#event ) stub_lead(  pre#  Tm#  F#event ) plottype(scatter) ciplottype(rcap) ///
together perturb(-0.15(0.15)0.15)  noautolegend ///
	graph_opt(title("Total count of blood donations", size(medlarge)) ///
		xtitle("Periods since the event") ytitle("Average effect") ///
		xlabel(-5(1)4,nogrid) ylabel(-0.15(0.05)0.15,nogrid) ///
		legend(order( 1 "Borusyak et al." 3 "Callaway-Sant'Anna"  ///
				5 "Sun-Abraham"  ) size(*0.8) ring(0) rows(3) pos(8) ) ///
		xline(0, lcolor(gs8) lpattern(dash)) ///
		yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
	) 	///
	lag_opt1(msymbol(Th) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.6)) ///
	lag_opt2(msymbol(O) color(turquoise*0.7)) lag_ci_opt2(color(turquoise*0.7)) ///
	lag_opt3(msymbol(Dh) color(cranberry*0.7)) lag_ci_opt3(color(cranberry*0.7)) 
*Count of whole blood donations
event_plot  borw csw  saw_b#saw_v , ///
 stub_lag( tau#  Tp#  L#event ) stub_lead(  pre#  Tm#  F#event ) plottype(scatter) ciplottype(rcap) ///
together perturb(-0.15(0.15)0.15)  noautolegend ///
	graph_opt(title("Count of whole blood donations", size(medlarge)) ///
		xtitle("Periods since the event") ytitle("Average effect") ///
		xlabel(-5(1)4,nogrid) ylabel(-0.15(0.05)0.15,nogrid) ///
		legend(order( 1 "Borusyak et al." 3 "Callaway-Sant'Anna"  ///
				5 "Sun-Abraham"  ) size(*0.8) ring(0) rows(3) pos(8) ) ///
		xline(0, lcolor(gs8) lpattern(dash)) ///
		yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
	) 	///
	lag_opt1(msymbol(Th) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.6)) ///
	lag_opt2(msymbol(O) color(turquoise*0.7)) lag_ci_opt2(color(turquoise*0.7)) ///
	lag_opt3(msymbol(Dh) color(cranberry*0.7)) lag_ci_opt3(color(cranberry*0.7)) 
*Blood donor eligibility
event_plot  bore cse  sae_b#sae_v , ///
 stub_lag(tau#  Tp#  L#event ) stub_lead(  pre#  Tm#  F#event ) plottype(scatter) ciplottype(rcap) ///
together perturb(-0.325(0.13)0.455)  noautolegend ///
	graph_opt(title("Blood donor eligibility rate", size(medlarge)) ///
		xtitle("Periods since the event") ytitle("Average effect") ///
		xlabel(-5(1)4,nogrid) ylabel(-0.15(0.05)0.1,nogrid) ///
		legend(order( 1 "Borusyak et al." 3 "Callaway-Sant'Anna"  ///
				5 "Sun-Abraham"  ) size(*0.8) ring(0) rows(3) pos(8) ) ///
		xline(0, lcolor(gs8) lpattern(dash)) ///
		yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
	) 	///
	lag_opt1(msymbol(Th) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.6)) ///
	lag_opt2(msymbol(O) color(turquoise*0.7)) lag_ci_opt2(color(turquoise*0.7)) ///
	lag_opt3(msymbol(Dh) color(cranberry*0.7)) lag_ci_opt3(color(cranberry*0.7)) 

*=====Alternative outcomes for blood safety=====*
*********Borusyak
replace treat_year=. if treat_year==0
*ALT detection qualification rate
did_imputation ALT_rate province year treat_year, controls(lnGDP lnpop lnstudent) allhorizons pretrends(5)  autosample minn(0) tol(5) maxit(100)
event_plot, default_look
estimates store bora
*HBV detection qualification rate
did_imputation hbv_rate province year treat_year, controls(lnGDP lnpop lnstudent) allhorizons pretrends(5)  autosample minn(0) tol(5) maxit(100)
event_plot, default_look
estimates store borb
*Syphilis detection qualification rate
did_imputation mei_rate province year treat_year, controls(lnGDP lnpop lnstudent) allhorizons pretrends(5)  autosample minn(0) tol(5) maxit(100)
event_plot, default_look
estimates store borm

*******Sun & Abraham
clear
use "E:\Blood donation\DiD\blood_sample.dta"
 gen K = year-treat_year
 gen controlcohort = D==0
 forvalues l = 0/4 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event
*ALT detection qualification rate
 eventstudyinteract ALT_rate L*event F*event , vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort)    covariates(lnGDP lnpop lnstudent)  
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Sun and Abraham (2020)")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix saa_b = e(b_iw) // storing the estimates for later
matrix saa_v = e(V_iw)
*HBV detection qualification rate
 eventstudyinteract hbv_rate L*event F*event   ,  vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort)    covariates(lnGDP lnpop lnstudent)  
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Sun and Abraham (2020)")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sab_b = e(b_iw) // storing the estimates for later
matrix sab_v = e(V_iw)
*Syphilis detection qualification rate
 eventstudyinteract mei_rate L*event F*event , vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort)    covariates(lnGDP lnpop lnstudent)  
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Sun and Abraham (2020)")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sam_b = e(b_iw) // storing the estimates for later
matrix sam_v = e(V_iw)

*Callaway & SantAnna (2021)
tab treat_year
replace treat_year=0 if treat_year==.
tab treat_year
*ALT detection qualification rate
csdid ALT_rate, cov(lnpop lnGDP lnstudent) ivar (province) time(year) gvar (treat_year) method(dripw )   notyet 
estat event, window (-5 4)  estore(csa) // 
csdid_plot, style(rcap ) title (Blood donor eligibility rate)
estat pretrend
*HBV detection qualification rate
csdid hbv_rate, cov(lnpop lnGDP lnstudent) ivar (province) time(year) gvar (treat_year) method(dripw )   notyet 
estat event, window (-5 4)  estore(csb) // 
csdid_plot, style(rcap ) title (Blood donor eligibility rate)
estat pretrend
*Syphilis detection qualification rate
csdid mei_rate, cov(lnpop lnGDP lnstudent) ivar (province) time(year) gvar (treat_year) method(dripw )   notyet 
estat event, window (-5 4)  estore(csm) // 
csdid_plot, style(rcap ) title (Blood donor eligibility rate)
estat pretrend

*graph output
*ALT detection qualification rate
	event_plot  bora csa  saa_b#saa_v , ///
 stub_lag(tau#  Tp#  L#event ) stub_lead(pre#  Tm#  F#event ) plottype(scatter) ciplottype(rcap) ///
together perturb(-0.15(0.15)0.15)  noautolegend ///
	graph_opt(title("ALT detection qualification rate", size(medlarge)) ///
		xtitle("Periods since the event") ytitle("Average effect") ///
		xlabel(-5(1)4,nogrid) ylabel(-0.15(0.05)0.1,nogrid) ///
		legend(order( 1 "Borusyak et al." 3 "Callaway-Sant'Anna"  ///
				5 "Sun-Abraham"  ) size(*0.8) ring(0) rows(3) pos(8) ) ///
		xline(0, lcolor(gs8) lpattern(dash)) ///
		yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
	) 	///
	lag_opt1(msymbol(Th) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.6)) ///
	lag_opt2(msymbol(O) color(turquoise*0.7)) lag_ci_opt2(color(turquoise*0.7)) ///
	lag_opt3(msymbol(Dh) color(cranberry*0.7)) lag_ci_opt3(color(cranberry*0.7)) 
*HBV detection qualification rate
		event_plot  borb csb  sab_b#sab_v , ///
 stub_lag( tau#  Tp#  L#event ) stub_lead(  pre#  Tm#  F#event ) plottype(scatter) ciplottype(rcap) ///
together perturb(-0.15(0.15)0.15)  noautolegend ///
	graph_opt(title("HBV detection qualification rate", size(medlarge)) ///
		xtitle("Periods since the event") ytitle("Average effect") ///
		xlabel(-5(1)4,nogrid) ylabel(-0.005(0.0025)0.005,nogrid) ///
		legend(order( 1 "Borusyak et al." 3 "Callaway-Sant'Anna"  ///
				5 "Sun-Abraham"  ) size(*0.8) ring(0) rows(3) pos(8) ) ///
		xline(0, lcolor(gs8) lpattern(dash)) ///
		yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
	) 	///
	lag_opt1(msymbol(Th) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.6)) ///
	lag_opt2(msymbol(O) color(turquoise*0.7)) lag_ci_opt2(color(turquoise*0.7)) ///
	lag_opt3(msymbol(Dh) color(cranberry*0.7)) lag_ci_opt3(color(cranberry*0.7)) 
*Syphilis detection qualification rate
		event_plot  borm csm  sam_b#sac_v , ///
 stub_lag(tau#  Tp#  L#event ) stub_lead( pre#  Tm#  F#event ) plottype(scatter) ciplottype(rcap) ///
together perturb(-0.15(0.15)0.15)  noautolegend ///
	graph_opt(title("Syphilis detection qualification rate ", size(medlarge)) ///
		xtitle("Periods since the event") ytitle("Average effect") ///
		xlabel(-5(1)4,nogrid) ylabel(-0.008(0.004)0.008,nogrid) ///
		legend(order( 1 "Borusyak et al." 3 "Callaway-Sant'Anna"  ///
				5 "Sun-Abraham"  ) size(*0.8) ring(0) rows(3) pos(8) ) ///
		xline(0, lcolor(gs8) lpattern(dash)) ///
		yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
	) 	///
	lag_opt1(msymbol(Th) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.6)) ///
	lag_opt2(msymbol(O) color(turquoise*0.7)) lag_ci_opt2(color(turquoise*0.7)) ///
	lag_opt3(msymbol(Dh) color(cranberry*0.7)) lag_ci_opt3(color(cranberry*0.7)) 

**Placebo test: HIV/AIDS incidence
use "E:\blood donation\DiD\data_province.dta" ,clear
merge m:1 province using "E:\blood donation\DiD\hiv incidence.dta", force
keep if _merge == 3
gen hiv_inci = .
forvalues i=2012/2018{
	replace hiv_inci = incidence`i' if year == `i'
}
drop _merge

gen K = year-treat_year
gen lastcohort = treat_year>2018
 forvalues l = 0/4 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event

eventstudyinteract hiv_inci L*event F*event lnGDP lnpop lnstudent, vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(lastcohort)    
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("incidence of HIV/AIDS")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sah_b = e(b_iw) // storing the estimates for later
matrix sah_v = e(V_iw)

csdid hiv_inci, ivar (province) time(year) gvar (treat_year) method(dripw )    cov(lnpop lnGDP lnstudent)
estat event, window (-5 4)  estore(ch) // 
csdid_plot, style(rcap ) title (Total number of blood donations) ylabel(-0.2(0.1)0.2,nogrid)  xlabel(-5(1)4,nogrid)
estat pretrend

replace treat_year=. if treat_year==0
did_imputation hiv_inci province year treat_year,allhorizons pretrends(5)  autosample minn(0) tol(5) maxit(100)
event_plot, default_look
estimates store borh

event_plot  borh ch  sah_b#sah_v , ///
 stub_lag(tau#  Tp#  L#event ) stub_lead(  pre#  Tm#  F#event ) plottype(scatter) ciplottype(rcap) ///
together perturb(-0.325(0.13)0.455)  noautolegend ///
	graph_opt(title("Incidence of HIV/AIDS", size(medlarge)) ///
		xtitle("Periods since the event") ytitle("Average effect") ///
		xlabel(-5(1)4,nogrid) ylabel(-5(2.5)5,nogrid) ///
		legend(order( 1 "Borusyak et al." 3 "Callaway-Sant'Anna"  ///
				5 "Sun-Abraham"  ) size(*0.8) ring(0) rows(3) pos(8) ) ///
		xline(0, lcolor(gs8) lpattern(dash)) ///
		yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
	) 	///
	lag_opt1(msymbol(Th) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.6)) ///
	lag_opt2(msymbol(O) color(turquoise*0.7)) lag_ci_opt2(color(turquoise*0.7)) ///
	lag_opt3(msymbol(Dh) color(cranberry*0.7)) lag_ci_opt3(color(cranberry*0.7)) 


///Coarsened exact matching 	
*province level
clear
use "E:\Blood donation\DiD\data_province.dta" 
imb lnGDP, treatment(D) 
cem lnGDP, treatment(D) 
replace K = year-treat_year
gen controlcohort = D==0
 forvalues l = 0/4 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event

eventstudyinteract ln_sum L*event F*event if cem_weight !=0 ,  vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort)   covariates(lnGDP  lnpop lnstudent) 
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Total count of blood donations")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sakd_b = e(b_iw) // storing the estimates for later
matrix sakd_v = e(V_iw)
 mat sakd_b1 = J(1,10,.)
forvalues i = 1/5{
	mat sakd_b1[1,`i'] = sakd_b[1,`i']
}
forvalues i = 7/9{
	mat sakd_b1[1,`i'] = sakd_b[1,`i'-1]
}
mat sakd_b1[1,6] = 0
mat list sakd_b1 

mat sakd_v1 = J(9,9,.)
forvalues i = 1/5 {
	mat sakd_v1[`i',1] = sakd_v[`i',1]
	mat sakd_v1[`i',2] = sakd_v[`i',2]
	mat sakd_v1[`i',3] = sakd_v[`i',3]
	mat sakd_v1[`i',4] = sakd_v[`i',4]
	mat sakd_v1[`i',5] = sakd_v[`i',5]
}
forvalues i = 7/9{
	mat sakd_v1[`i',7] = sakd_v[`i'-1,6]
	mat sakd_v1[`i',8] = sakd_v[`i'-1,7]
	mat sakd_v1[`i',9] = sakd_v[`i'-1,8]
}
forvalues i = 7/9{
	mat sakd_v1[`i',1] = sakd_v[`i'-1,1]
	mat sakd_v1[`i',2] = sakd_v[`i'-1,2]
	mat sakd_v1[`i',3] = sakd_v[`i'-1,3]

	mat sakd_v1[1,`i'] = sakd_v[1,`i'-1]
	mat sakd_v1[2,`i'] = sakd_v[2,`i'-1]
	mat sakd_v1[3,`i'] = sakd_v[3,`i'-1]

}
forvalues i = 1/9{
	mat sakd_v1[6,`i'] = 0
}
forvalues i = 1/9{
	mat sakd_v1[`i',6] = 0
}
mat list sakd_v
mat list sakd_v1

mat colnames sakd_b1 = "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd" "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  
mat colnames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  
mat rownames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd"   "Ds_pre3_kd" "Ds_pre4_kd" 
mat list sakd_b1
mat list sakd_v1

event_plot sakd_b1#sakd_v1,   graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-4(1)4, nogrid) title("Total count of blood donations")  ///
ylabel(-0.1(0.05)0.1, nogrid)    ///
xline(-1, lcolor(gs8) lpattern(dash)) ///
yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
name(SA, replace)) stub_lag(Ds_post#_kd) stub_lead(Ds_pre#_kd) together  ciplottype(rcap) ///
lag_opt1(msymbol(Sh) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.9)  ) 
	
*city level
 use "E:\Blood donation\DiD\data_city.dta" ,clear

imb lnGDP  lnpop lnstudent    , treatment(D) 
cem  lnGDP  lnpop lnstudent    , treatment(D) 
gen K = year-treat_year
gen controlcohort = D==0
 forvalues l = 0/4 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event
 
eventstudyinteract ln_sum L*event F*event   if cem_weight !=0 ,  vce(cluster city) absorb(city year) cohort(treat_year) control_cohort(controlcohort)    covariates(lnGDP  lnpop lnstudent)
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Total count of blood donations")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 

matrix sakd_b = e(b_iw) // storing the estimates for later
matrix sakd_v = e(V_iw)
 mat sakd_b1 = J(1,10,.)
forvalues i = 1/5{
	mat sakd_b1[1,`i'] = sakd_b[1,`i']
}
forvalues i = 7/9{
	mat sakd_b1[1,`i'] = sakd_b[1,`i'-1]
}
mat sakd_b1[1,6] = 0
mat list sakd_b1 

mat sakd_v1 = J(9,9,.)
forvalues i = 1/5 {
	mat sakd_v1[`i',1] = sakd_v[`i',1]
	mat sakd_v1[`i',2] = sakd_v[`i',2]
	mat sakd_v1[`i',3] = sakd_v[`i',3]
	mat sakd_v1[`i',4] = sakd_v[`i',4]
	mat sakd_v1[`i',5] = sakd_v[`i',5]
}
forvalues i = 7/9{
	mat sakd_v1[`i',7] = sakd_v[`i'-1,6]
	mat sakd_v1[`i',8] = sakd_v[`i'-1,7]
	mat sakd_v1[`i',9] = sakd_v[`i'-1,8]
}
forvalues i = 7/9{
	mat sakd_v1[`i',1] = sakd_v[`i'-1,1]
	mat sakd_v1[`i',2] = sakd_v[`i'-1,2]
	mat sakd_v1[`i',3] = sakd_v[`i'-1,3]

	mat sakd_v1[1,`i'] = sakd_v[1,`i'-1]
	mat sakd_v1[2,`i'] = sakd_v[2,`i'-1]
	mat sakd_v1[3,`i'] = sakd_v[3,`i'-1]

}
forvalues i = 1/9{
	mat sakd_v1[6,`i'] = 0
}
forvalues i = 1/9{
	mat sakd_v1[`i',6] = 0
}
mat list sakd_v
mat list sakd_v1

mat colnames sakd_b1 = "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd" "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  
mat colnames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  
mat rownames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd"   "Ds_pre3_kd" "Ds_pre4_kd" 
mat list sakd_b1
mat list sakd_v1

event_plot sakd_b1#sakd_v1,   graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-4(1)4, nogrid) title("Total count of blood donations")  ///
ylabel(-0.05(0.025)0.05, nogrid)    ///
xline(-1, lcolor(gs8) lpattern(dash)) ///
yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
name(SA, replace)) stub_lag(Ds_post#_kd) stub_lead(Ds_pre#_kd) together  ciplottype(rcap) ///
lag_opt1(msymbol(Sh) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.9)  ) 


////// Falsification test
clear
use "E:\Blood donation\DiD\data_province.dta" 

gen controlcohort = (treat_year>2018  | treat_year==0)
 forvalues l = 0/4 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event

 gen ln_count=ln(edu_donation)
 
 eventstudyinteract ln_count L*event F*event  ,  vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort)    covariates(lnGDP lnpop)
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Total count of blood donations")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sakd_b = e(b_iw) // storing the estimates for later
matrix sakd_v = e(V_iw)
mat sakd_b1 = J(1,10,.)
forvalues i = 1/5{
	mat sakd_b1[1,`i'] = sakd_b[1,`i']
}
forvalues i = 7/10{
	mat sakd_b1[1,`i'] = sakd_b[1,`i'-1]
}
mat sakd_b1[1,6] = 0
mat list sakd_b1 

mat sakd_v1 = J(10,10,.)
forvalues i = 1/5 {
	mat sakd_v1[`i',1] = sakd_v[`i',1]
	mat sakd_v1[`i',2] = sakd_v[`i',2]
	mat sakd_v1[`i',3] = sakd_v[`i',3]
	mat sakd_v1[`i',4] = sakd_v[`i',4]
	mat sakd_v1[`i',5] = sakd_v[`i',5]
}
forvalues i = 7/10{
	mat sakd_v1[`i',7] = sakd_v[`i'-1,6]
	mat sakd_v1[`i',8] = sakd_v[`i'-1,7]
	mat sakd_v1[`i',9] = sakd_v[`i'-1,8]
	mat sakd_v1[`i',10] = sakd_v[`i'-1,9]
}
forvalues i = 7/10{
	mat sakd_v1[`i',1] = sakd_v[`i'-1,1]
	mat sakd_v1[`i',2] = sakd_v[`i'-1,2]
	mat sakd_v1[`i',3] = sakd_v[`i'-1,3]
	mat sakd_v1[`i',4] = sakd_v[`i'-1,4]
	mat sakd_v1[1,`i'] = sakd_v[1,`i'-1]
	mat sakd_v1[2,`i'] = sakd_v[2,`i'-1]
	mat sakd_v1[3,`i'] = sakd_v[3,`i'-1]
	mat sakd_v1[4,`i'] = sakd_v[4,`i'-1]
}
forvalues i = 1/10{
	mat sakd_v1[6,`i'] = 0
}
forvalues i = 1/10{
	mat sakd_v1[`i',6] = 0
}
mat list sakd_v
mat list sakd_v1

mat colnames sakd_b1 = "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd" "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  "Ds_pre5_kd" 
mat colnames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  "Ds_pre5_kd" 
mat rownames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd"   "Ds_pre3_kd" "Ds_pre4_kd" "Ds_pre5_kd" 
mat list sakd_b1
mat list sakd_v1

event_plot sakd_b1#sakd_v1,   graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Total count of blood donations")  ///
ylabel(-1(0.25)1)    ///
xline(-1, lcolor(gs8) lpattern(dash)) ///
yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
name(SA, replace)) stub_lag(Ds_post#_kd) stub_lead(Ds_pre#_kd) together  ciplottype(rcap) ///
lag_opt1(msymbol(Sh) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.9)  ) 

 

//////Difference-in-differences estimators before and after policy implementation
**province level
clear
use "E:\Blood donation\DiD\data_province.dta" 
gen K = year-treat_year

gen controlcohort = D==0 

 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event
gen P0event=K==0
gen P1event=K>=1 & K<=4

eventstudyinteract ln_sum F*event  P*event   ,  vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort)    covariates(lnGDP lnpop lnstudent)
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Total count of blood donations")  ///
name(SA, replace)) stub_lag(P#event) stub_lead(F#event) together 
matrix sat_b = e(b_iw) // storing the estimates for later
matrix sat_v = e(V_iw)

eventstudyinteract lntbl_pop F*event  P*event,  vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort)    covariates(lnGDP lnpop lnstudent)
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Total count of blood donations")  ///
name(SA, replace)) stub_lag(P#event) stub_lead(F#event) together 
matrix sat_b = e(b_iw) // storing the estimates for later
matrix sat_v = e(V_iw)
	
eventstudyinteract eli_rate F*event  P*event,  vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort)    covariates(lnGDP lnpop lnstudent)
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Total count of blood donations")  ///
name(SA, replace)) stub_lag(P#event) stub_lead(F#event) together 
matrix sat_b = e(b_iw) // storing the estimates for later
matrix sat_v = e(V_iw)

**city level
clear
use "E:\Blood donation\DiD\data_city.dta", clear
gen K = year-treat_year

gen controlcohort = D==0
gen P0event=treat_year==year
gen P1event=treat_year>year & treat_year<2018

 forvalues l = 0/4 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event

eventstudyinteract ln_sum F*event  P*event   , covariates(lnGDP lnstudent lnpop) vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort)    
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Total count of blood donations")  ///
name(SA, replace)) stub_lag(P#event) stub_lead(F#event) together 
matrix sat_b = e(b_iw) // storing the estimates for later
matrix sat_v = e(V_iw)	
	
//Alternative outcomes
**Descriptive Statistics of Public Transport Ridership, Medical Visits, and A-Level Tourist Attraction Attendance within the Study Period
use "E:\Blood donation\DiD\data_intervention2.dta",clear   
logout, save (tab1_A) word  replace: ///
tabstat  ticket1 scenepop1  medpop pubtran, ///
by (year ) stats (n mean sd  p25 p50 p75) format (%10.3f) column(stats)
 
   	 ttest ticket1 if year==2012,by(treat)
	 ttest ticket1 if year==2013,by(treat)
	 	 ttest ticket1 if year==2014,by(treat)
		 	 ttest ticket1 if year==2015,by(treat)
			 	 ttest ticket1 if year==2016,by(treat)
				 	 ttest ticket1 if year==2017,by(treat)
					 		 ttest ticket1 if year==2018,by(treat)
					 		 ttest ticket1 ,by(treat)
   	 ttest scenepop1 if year==2012,by(treat)
	 ttest scenepop1 if year==2013,by(treat)
	 	 ttest scenepop1 if year==2014,by(treat)
		 	 ttest scenepop1 if year==2015,by(treat)
			 	 ttest scenepop1 if year==2016,by(treat)
				 	 ttest scenepop1 if year==2017,by(treat)
					 		 ttest scenepop1 if year==2018,by(treat)
					 		 ttest scenepop1 ,by(treat)							 
	 ttest medpop if year==2012,by(treat)
	 ttest medpop if year==2013,by(treat)
	 	 ttest medpop if year==2014,by(treat)
		 	 ttest medpop if year==2015,by(treat)
			 	 ttest medpop if year==2016,by(treat)
				 	 ttest medpop if year==2017,by(treat)
					 		 ttest medpop if year==2018,by(treat)
					 		 ttest medpop ,by(treat)
	 	 ttest pubtran if year==2012,by(treat)
	 ttest pubtran if year==2013,by(treat)
	 	 ttest pubtran if year==2014,by(treat)
		 	 ttest pubtran if year==2015,by(treat)
			 	 ttest pubtran if year==2016,by(treat)
				 	 ttest pubtran if year==2017,by(treat)
					 		 ttest pubtran if year==2018,by(treat)
					 		 ttest pubtran ,by(treat)

							 
**Ticket revenue of A-Level Scenic spots
use "E:\Blood donation\DiD\data_province.dta", clear
gen ln_ticket=ln(ticket_1)
gen K = year-treat_year
gen controlcohort = treat_year>2018 |treat_year==0
 forvalues l = 0/4 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event

eventstudyinteract ln_ticket L*event F*event   ,   vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort) covariates(lnGDP lnpop)
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Ticket revenue of A-Level Scenic spots")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sakd_b = e(b_iw) // storing the estimates for later
matrix sakd_v = e(V_iw)
mat sakd_b1 = J(1,10,.)
mat sakd_b1 = J(1,10,.)
forvalues i = 1/5{
	mat sakd_b1[1,`i'] = sakd_b[1,`i']
}
forvalues i = 7/10{
	mat sakd_b1[1,`i'] = sakd_b[1,`i'-1]
}
mat sakd_b1[1,6] = 0
mat list sakd_b1 

mat sakd_v1 = J(10,10,.)
forvalues i = 1/5 {
	mat sakd_v1[`i',1] = sakd_v[`i',1]
	mat sakd_v1[`i',2] = sakd_v[`i',2]
	mat sakd_v1[`i',3] = sakd_v[`i',3]
	mat sakd_v1[`i',4] = sakd_v[`i',4]
	mat sakd_v1[`i',5] = sakd_v[`i',5]
}
forvalues i = 7/10{
	mat sakd_v1[`i',7] = sakd_v[`i'-1,6]
	mat sakd_v1[`i',8] = sakd_v[`i'-1,7]
	mat sakd_v1[`i',9] = sakd_v[`i'-1,8]
	mat sakd_v1[`i',10] = sakd_v[`i'-1,9]
}
forvalues i = 7/10{
	mat sakd_v1[`i',1] = sakd_v[`i'-1,1]
	mat sakd_v1[`i',2] = sakd_v[`i'-1,2]
	mat sakd_v1[`i',3] = sakd_v[`i'-1,3]
	mat sakd_v1[`i',4] = sakd_v[`i'-1,4]
	mat sakd_v1[1,`i'] = sakd_v[1,`i'-1]
	mat sakd_v1[2,`i'] = sakd_v[2,`i'-1]
	mat sakd_v1[3,`i'] = sakd_v[3,`i'-1]
	mat sakd_v1[4,`i'] = sakd_v[4,`i'-1]
}
forvalues i = 1/10{
	mat sakd_v1[6,`i'] = 0
}
forvalues i = 1/10{
	mat sakd_v1[`i',6] = 0
}
mat list sakd_v
mat list sakd_v1

mat colnames sakd_b1 = "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd" "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  "Ds_pre5_kd" 
mat colnames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  "Ds_pre5_kd" 
mat rownames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd"   "Ds_pre3_kd" "Ds_pre4_kd" "Ds_pre5_kd" 
mat list sakd_b1
mat list sakd_v1

event_plot sakd_b1#sakd_v1,   graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4,nogrid) title("Ticket revenue of A-Level Scenic spots ")  ///
ylabel(-1(0.5)1,nogrid)    ///
xline(-1, lcolor(gs8) lpattern(dash)) ///
yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
name(SA, replace)) stub_lag(Ds_post#_kd) stub_lead(Ds_pre#_kd) together  ciplottype(rcap) ///
lag_opt1(msymbol(Sh) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.9)  ) 


///Awards  
use "E:\Blood donation\DiD\data_province.dta", clear
keep if year==2012| year==2014 |year==2016 |year==2018
gen jiang=jin+yin+tong
replace treat_year=0 if treat_year>2018

****Parallel trends
bysort year D: egen mean_tong = mean(tong)
bysort year D: egen mean_yin = mean(yin)
bysort year D: egen mean_jin = mean(jin)
bysort year D: egen mean_jiang = mean(jiang)
*Bronze award for voluntary blood donation
twoway line mean_tong year if D == 0, sort || ///
line mean_tong year if D == 1, sort lpattern(dash) ///
legend(label(1 "Control") label(2 "Treated")) ///
ytitle("Bronze award for voluntary blood donation") xlabel(,nogrid) ylabel(0(5000)25000, nogrid) title("Bronze award for voluntary blood donation ")  
*Sliver award for voluntary blood donation
twoway line mean_yin year if D == 0, sort || ///
line mean_yin year if D == 1, sort lpattern(dash) ///
legend(label(1 "Control") label(2 "Treated")) ///
ytitle("Sliver award for voluntary blood donation") xlabel(,nogrid) ylabel(0(2500)10000, nogrid) title("Sliver award for voluntary blood donation ")  
*Gold award for voluntary blood donation
twoway line mean_jin year if D == 0, sort || ///
line mean_jin year if D == 1, sort lpattern(dash) ///
legend(label(1 "Control") label(2 "Treated")) ///
ytitle("Gold award for voluntary blood donation") xlabel(,nogrid) ylabel(0(2500)10000, nogrid) title("Gold award for voluntary blood donation ")  
*Total of the three awards
twoway line mean_jiang year if D == 0, sort || ///
line mean_jiang year if D == 1, sort lpattern(dash) ///
legend(label(1 "Control") label(2 "Treated")) ///
ytitle("Total of the three awards") xlabel(,nogrid) ylabel(0(10000)40000, nogrid) title("Total of the three awards ")  

****Sun-Abraham
gen K = year-treat_year
gen controlcohort = D==0
 forvalues l = 0/1 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/2 {
     gen F`l'event = K==-`l'
 }
 drop F1event
 
*Total of the three awards
eventstudyinteract jiang L*event F*event    ,covariates(lnGDP)  vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort)
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Total of the three awards")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sakd_b = e(b_iw) // storing the estimates for later
matrix sakd_v = e(V_iw)
 mat sakd_b1 = J(1,4,.)
mat sakd_b1 = J(1,4,.)
forvalues i = 1/2{
	mat sakd_b1[1,`i'] = sakd_b[1,`i']
}
forvalues i = 4/4{
	mat sakd_b1[1,`i'] = sakd_b[1,`i'-1]
}
mat sakd_b1[1,3] = 0
mat list sakd_b1 

mat sakd_v1 = J(4,4,.)
forvalues i = 1/2 {
	mat sakd_v1[`i',1] = sakd_v[`i',1]
	mat sakd_v1[`i',2] = sakd_v[`i',2]
}
forvalues i = 4/4{
	mat sakd_v1[`i',4] = sakd_v[`i'-1,3]
}
forvalues i = 4/4{
	mat sakd_v1[`i',1] = sakd_v[`i'-1,1]
	mat sakd_v1[1,`i'] = sakd_v[1,`i'-1]
}
forvalues i = 1/4{
	mat sakd_v1[3,`i'] = 0
}
forvalues i = 1/4{
	mat sakd_v1[`i',3] = 0
}
mat list sakd_v
mat list sakd_v1

mat colnames sakd_b1 = "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd"
mat colnames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd" 
mat rownames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd"   
mat list sakd_b1
mat list sakd_v1

event_plot sakd_b1#sakd_v1,   graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-2(1)1,nogrid) title("Total of the three awards")  ///
ylabel(-20000(10000)20000,nogrid)    ///
xline(-1, lcolor(gs8) lpattern(dash)) ///
yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
name(SA, replace)) stub_lag(Ds_post#_kd) stub_lead(Ds_pre#_kd) together  ciplottype(rcap) ///
lag_opt1(msymbol(Sh) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.9)  ) 
	
*Bronze award for voluntary blood donation
eventstudyinteract tong L*event F*event    ,covariates(lnGDP)  vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort)
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Bronze award for voluntary blood donation")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sakd_b = e(b_iw) // storing the estimates for later
matrix sakd_v = e(V_iw)
mat sakd_b1 = J(1,4,.)
mat sakd_b1 = J(1,4,.)
forvalues i = 1/2{
	mat sakd_b1[1,`i'] = sakd_b[1,`i']
}
forvalues i = 4/4{
	mat sakd_b1[1,`i'] = sakd_b[1,`i'-1]
}
mat sakd_b1[1,3] = 0
mat list sakd_b1 

mat sakd_v1 = J(4,4,.)
forvalues i = 1/2 {
	mat sakd_v1[`i',1] = sakd_v[`i',1]
	mat sakd_v1[`i',2] = sakd_v[`i',2]
}
forvalues i = 4/4{
	mat sakd_v1[`i',4] = sakd_v[`i'-1,3]
}
forvalues i = 4/4{
	mat sakd_v1[`i',1] = sakd_v[`i'-1,1]
	mat sakd_v1[1,`i'] = sakd_v[1,`i'-1]
}
forvalues i = 1/4{
	mat sakd_v1[3,`i'] = 0
}
forvalues i = 1/4{
	mat sakd_v1[`i',3] = 0
}
mat list sakd_v
mat list sakd_v1

mat colnames sakd_b1 = "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd"
mat colnames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd" 
mat rownames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd"   
mat list sakd_b1
mat list sakd_v1

event_plot sakd_b1#sakd_v1,   graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-2(1)1,nogrid) title("Bronze award for voluntary blood donation ")  ///
ylabel(-15000(5000)15000,nogrid)    ///
xline(-1, lcolor(gs8) lpattern(dash)) ///
yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
name(SA, replace)) stub_lag(Ds_post#_kd) stub_lead(Ds_pre#_kd) together  ciplottype(rcap) ///
lag_opt1(msymbol(Sh) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.9)  ) 


*Silver award for voluntary blood donation
eventstudyinteract yin L*event F*event   ,   vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort) covariates(lnGDP)  
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-4(2)2) title("Silver award for voluntary blood donation")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sakd_b = e(b_iw) // storing the estimates for later
matrix sakd_v = e(V_iw)
mat sakd_b1 = J(1,4,.)
mat sakd_b1 = J(1,4,.)
forvalues i = 1/2{
	mat sakd_b1[1,`i'] = sakd_b[1,`i']
}
forvalues i = 4/4{
	mat sakd_b1[1,`i'] = sakd_b[1,`i'-1]
}
mat sakd_b1[1,3] = 0
mat list sakd_b1 

mat sakd_v1 = J(4,4,.)
forvalues i = 1/2 {
	mat sakd_v1[`i',1] = sakd_v[`i',1]
	mat sakd_v1[`i',2] = sakd_v[`i',2]
}
forvalues i = 4/4{
	mat sakd_v1[`i',4] = sakd_v[`i'-1,3]
}
forvalues i = 4/4{
	mat sakd_v1[`i',1] = sakd_v[`i'-1,1]
	mat sakd_v1[1,`i'] = sakd_v[1,`i'-1]
}
forvalues i = 1/4{
	mat sakd_v1[3,`i'] = 0
}
forvalues i = 1/4{
	mat sakd_v1[`i',3] = 0
}
mat list sakd_v
mat list sakd_v1

mat colnames sakd_b1 = "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd"
mat colnames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd" 
mat rownames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd"   
mat list sakd_b1
mat list sakd_v1

event_plot sakd_b1#sakd_v1,   graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-2(1)1,nogrid) title("Silver award for voluntary blood donation ")  ///
ylabel(-10000(5000)10000,nogrid)    ///
xline(-1, lcolor(gs8) lpattern(dash)) ///
yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
name(SA, replace)) stub_lag(Ds_post#_kd) stub_lead(Ds_pre#_kd) together  ciplottype(rcap) ///
lag_opt1(msymbol(Sh) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.9)  ) 


*Gold award for voluntary blood donation							
eventstudyinteract jin L*event F*event      ,  vce(cluster province) absorb(province year) cohort(treat_year) control_cohort(controlcohort) covariates(lnGDP)  
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-2(2)1) title("Gold award for voluntary blood donation")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sakd_b = e(b_iw) // storing the estimates for later
matrix sakd_v = e(V_iw)
mat sakd_b1 = J(1,4,.)
mat sakd_b1 = J(1,4,.)
forvalues i = 1/2{
	mat sakd_b1[1,`i'] = sakd_b[1,`i']
}
forvalues i = 4/4{
	mat sakd_b1[1,`i'] = sakd_b[1,`i'-1]
}
mat sakd_b1[1,3] = 0
mat list sakd_b1 

mat sakd_v1 = J(4,4,.)
forvalues i = 1/2 {
	mat sakd_v1[`i',1] = sakd_v[`i',1]
	mat sakd_v1[`i',2] = sakd_v[`i',2]
}
forvalues i = 4/4{
	mat sakd_v1[`i',4] = sakd_v[`i'-1,3]
}
forvalues i = 4/4{
	mat sakd_v1[`i',1] = sakd_v[`i'-1,1]
	mat sakd_v1[1,`i'] = sakd_v[1,`i'-1]
}
forvalues i = 1/4{
	mat sakd_v1[3,`i'] = 0
}
forvalues i = 1/4{
	mat sakd_v1[`i',3] = 0
}
mat list sakd_v
mat list sakd_v1

mat colnames sakd_b1 = "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd"
mat colnames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd" 
mat rownames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd"  "Ds_pre1_kd" "Ds_pre2_kd"   
mat list sakd_b1
mat list sakd_v1

event_plot sakd_b1#sakd_v1,   graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-2(1)1,nogrid) title("Gold award for voluntary blood donation ")  ///
ylabel(-10000(5000)10000,nogrid)    ///
xline(-1, lcolor(gs8) lpattern(dash)) ///
yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
name(SA, replace)) stub_lag(Ds_post#_kd) stub_lead(Ds_pre#_kd) together  ciplottype(rcap) ///
lag_opt1(msymbol(Sh) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.9)  ) 

//Robustness checks: synthetic DID
**SDID_event_bootstrap
sdid_event ln_sum province year D_st, vce(bootstrap) covariates(lnGDP lnpop lnstudent) brep(500) disag placebo(5)
mat list e(H) 
mat res = e(H)[2..11,1..5]
svmat res
gen id = _n - 1 if !mi(res1)
replace id = 5 - _n if _n >= 6 & !mi(res1)
sort id
twoway (rcap res3 res4 id, lc(black) fc(gs11%50)) (scatter res1 id, mc(black) ms(d)), legend(off) xtitle(Periods since the event) ytitle(Average effects) yline(0, lc(black) lp(-)) xline(0, lc(black) lp(solid)) 
graph export $figures/SDID_event_lnsum.png, replace
graph export $figures/SDID_event_lnsum.pdf, replace

drop res* id

sdid_event lntbl_pop province year D_st, vce(bootstrap) covariates(lnGDP lnpop lnstudent) brep(500) disag placebo(5)
mat list e(H) 
mat res = e(H)[2..11,1..5]
svmat res
gen id = _n - 1 if !mi(res1)
replace id = 5 - _n if _n >= 6 & !mi(res1)
sort id
twoway (rcap res3 res4 id, lc(black) fc(gs11%50)) (scatter res1 id, mc(black) ms(d)), legend(off) xtitle(Periods since the event) ytitle(Average effects) yline(0, lc(black) lp(-)) xline(0, lc(black) lp(solid)) 
graph export $figures/SDID_event_lnwbl.png, replace
graph export $figures/SDID_event_lnwbl.pdf, replace

drop res* id
sdid_event eli_rate province year D_st, vce(bootstrap) covariates(lnGDP lnpop lnstudent) brep(500) disag placebo(5)
mat list e(H) 
mat res = e(H)[2..11,1..5]
svmat res
gen id = _n - 1 if !mi(res1)
replace id = 5 - _n if _n >= 6 & !mi(res1)
sort id
twoway (rcap res3 res4 id, lc(black) fc(gs11%50)) (scatter res1 id, mc(black) ms(d)), legend(off) xtitle(Periods since the event) ytitle(Average effects) yline(0, lc(black) lp(-)) xline(0, lc(black) lp(solid)) 
graph export $figures/SDID_event_eli.png, replace
graph export $figures/SDID_event_eli.pdf, replace

**SDID_event bootstrap_semi-DiD results without pre-trends
sdid_event ln_sum province year D_st, vce(bootstrap) covariates(lnGDP lnpop lnstudent) brep(500) disag 
sdid_event lntbl_pop province year D_st, vce(bootstrap) covariates(lnGDP lnpop lnstudent) brep(500) disag 
sdid_event eli_rate province year D_st, vce(bootstrap) covariates(lnGDP lnpop lnstudent) brep(500) disag 



////////City-level robust analysis
*=====Sun & Abraham=====*
*******Total count of blood donations
use "E:\Blood donation\DiD\data_city.dta", clear
gen K = year-treat_year
gen controlcohort = D==0
 forvalues l = 0/4 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event

eventstudyinteract ln_sum L*event F*event  ,  vce(cluster city) absorb(city year) cohort(treat_year) control_cohort(controlcohort)  covariates(lnGDP lnpop lnstudent)
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Total count of blood donations")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sakd_b = e(b_iw) // storing the estimates for later
matrix sakd_v = e(V_iw)
mat sakd_b1 = J(1,10,.)
forvalues i = 1/5{
	mat sakd_b1[1,`i'] = sakd_b[1,`i']
}
forvalues i = 7/10{
	mat sakd_b1[1,`i'] = sakd_b[1,`i'-1]
}
mat sakd_b1[1,6] = 0
mat list sakd_b1 

mat sakd_v1 = J(10,10,.)
forvalues i = 1/5 {
	mat sakd_v1[`i',1] = sakd_v[`i',1]
	mat sakd_v1[`i',2] = sakd_v[`i',2]
	mat sakd_v1[`i',3] = sakd_v[`i',3]
	mat sakd_v1[`i',4] = sakd_v[`i',4]
	mat sakd_v1[`i',5] = sakd_v[`i',5]
}
forvalues i = 7/10{
	mat sakd_v1[`i',7] = sakd_v[`i'-1,6]
	mat sakd_v1[`i',8] = sakd_v[`i'-1,7]
	mat sakd_v1[`i',9] = sakd_v[`i'-1,8]
	mat sakd_v1[`i',10] = sakd_v[`i'-1,9]
}
forvalues i = 7/10{
	mat sakd_v1[`i',1] = sakd_v[`i'-1,1]
	mat sakd_v1[`i',2] = sakd_v[`i'-1,2]
	mat sakd_v1[`i',3] = sakd_v[`i'-1,3]
	mat sakd_v1[`i',4] = sakd_v[`i'-1,4]
	mat sakd_v1[1,`i'] = sakd_v[1,`i'-1]
	mat sakd_v1[2,`i'] = sakd_v[2,`i'-1]
	mat sakd_v1[3,`i'] = sakd_v[3,`i'-1]
	mat sakd_v1[4,`i'] = sakd_v[4,`i'-1]
}
forvalues i = 1/10{
	mat sakd_v1[6,`i'] = 0
}
forvalues i = 1/10{
	mat sakd_v1[`i',6] = 0
}
mat list sakd_v
mat list sakd_v1

mat colnames sakd_b1 = "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd" "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  "Ds_pre5_kd" 
mat colnames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  "Ds_pre5_kd" 
mat rownames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd"   "Ds_pre3_kd" "Ds_pre4_kd" "Ds_pre5_kd" 
mat list sakd_b1
mat list sakd_v1

event_plot sakd_b1#sakd_v1,   graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect" ) xlabel(-5(1)4 ,nogrid) title("Total count of blood donations")  ///
ylabel(-0.2(0.1)0.2 ,nogrid) ///
xline(-1, lcolor(gs8) lpattern(dash)  ) ///
yline(0, lcolor(gs8)) graphregion(color(white)  ) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
name(SA, replace)) stub_lag(Ds_post#_kd) stub_lead(Ds_pre#_kd) together  ciplottype(rcap) ///
lag_opt1(msymbol(Sh) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.9)  ) 


*******Count of whole blood donations
use "E:\Blood donation\DiD\data_city.dta", clear
gen K = year-treat_year
gen controlcohort = treat_year>2018
 forvalues l = 0/4 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event

eventstudyinteract lntbl_pop L*event F*event ,  vce(cluster city) absorb(city year) cohort(treat_year) control_cohort(controlcohort)   covariates(lnGDP lnpop lnstudent) 
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Count of whole blood donations")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sakd_b = e(b_iw) // storing the estimates for later
matrix sakd_v = e(V_iw)
mat sakd_b1 = J(1,10,.)
forvalues i = 1/5{
	mat sakd_b1[1,`i'] = sakd_b[1,`i']
}
forvalues i = 7/10{
	mat sakd_b1[1,`i'] = sakd_b[1,`i'-1]
}
mat sakd_b1[1,6] = 0
mat list sakd_b1 

mat sakd_v1 = J(10,10,.)
forvalues i = 1/5 {
	mat sakd_v1[`i',1] = sakd_v[`i',1]
	mat sakd_v1[`i',2] = sakd_v[`i',2]
	mat sakd_v1[`i',3] = sakd_v[`i',3]
	mat sakd_v1[`i',4] = sakd_v[`i',4]
	mat sakd_v1[`i',5] = sakd_v[`i',5]
}
forvalues i = 7/10{
	mat sakd_v1[`i',7] = sakd_v[`i'-1,6]
	mat sakd_v1[`i',8] = sakd_v[`i'-1,7]
	mat sakd_v1[`i',9] = sakd_v[`i'-1,8]
	mat sakd_v1[`i',10] = sakd_v[`i'-1,9]
}
forvalues i = 7/10{
	mat sakd_v1[`i',1] = sakd_v[`i'-1,1]
	mat sakd_v1[`i',2] = sakd_v[`i'-1,2]
	mat sakd_v1[`i',3] = sakd_v[`i'-1,3]
	mat sakd_v1[`i',4] = sakd_v[`i'-1,4]
	mat sakd_v1[1,`i'] = sakd_v[1,`i'-1]
	mat sakd_v1[2,`i'] = sakd_v[2,`i'-1]
	mat sakd_v1[3,`i'] = sakd_v[3,`i'-1]
	mat sakd_v1[4,`i'] = sakd_v[4,`i'-1]
}
forvalues i = 1/10{
	mat sakd_v1[6,`i'] = 0
}
forvalues i = 1/10{
	mat sakd_v1[`i',6] = 0
}
mat list sakd_v
mat list sakd_v1

mat colnames sakd_b1 = "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd" "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  "Ds_pre5_kd" 
mat colnames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  "Ds_pre5_kd" 
mat rownames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd"   "Ds_pre3_kd" "Ds_pre4_kd" "Ds_pre5_kd" 
mat list sakd_b1
mat list sakd_v1

event_plot sakd_b1#sakd_v1,   graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4,nogrid) title("Count of whole blood donations")  ///
ylabel(-0.2(0.1)0.2,nogrid) ///
xline(-1, lcolor(gs8) lpattern(dash)) ///
yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
name(SA, replace)) stub_lag(Ds_post#_kd) stub_lead(Ds_pre#_kd) together  ciplottype(rcap) ///
lag_opt1(msymbol(Sh) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.9)  ) 

*************Blood donor eligibility rate
use "E:\Blood donation\DiD\data_city.dta", clear
gen K = year-treat_year
gen controlcohort = treat_year>2018
 forvalues l = 0/4 {
     gen L`l'event = K==`l'
 }
 forvalues l = 1/5 {
     gen F`l'event = K==-`l'
 }
 drop F1event

eventstudyinteract eli_rate L*event F*event ,  vce(cluster city) absorb(city year) cohort(treat_year) control_cohort(controlcohort)  covariates(lnGDP lnpop lnstudent)  
event_plot e(b_iw)#e(V_iw), default_look graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4) title("Blood donor eligibility rate")  ///
name(SA, replace)) stub_lag(L#event) stub_lead(F#event) together 
matrix sakd_b = e(b_iw) // storing the estimates for later
matrix sakd_v = e(V_iw)
mat sakd_b1 = J(1,10,.)
forvalues i = 1/5{
	mat sakd_b1[1,`i'] = sakd_b[1,`i']
}
forvalues i = 7/10{
	mat sakd_b1[1,`i'] = sakd_b[1,`i'-1]
}
mat sakd_b1[1,6] = 0
mat list sakd_b1 

mat sakd_v1 = J(10,10,.)
forvalues i = 1/5 {
	mat sakd_v1[`i',1] = sakd_v[`i',1]
	mat sakd_v1[`i',2] = sakd_v[`i',2]
	mat sakd_v1[`i',3] = sakd_v[`i',3]
	mat sakd_v1[`i',4] = sakd_v[`i',4]
	mat sakd_v1[`i',5] = sakd_v[`i',5]
}
forvalues i = 7/10{
	mat sakd_v1[`i',7] = sakd_v[`i'-1,6]
	mat sakd_v1[`i',8] = sakd_v[`i'-1,7]
	mat sakd_v1[`i',9] = sakd_v[`i'-1,8]
	mat sakd_v1[`i',10] = sakd_v[`i'-1,9]
}
forvalues i = 7/10{
	mat sakd_v1[`i',1] = sakd_v[`i'-1,1]
	mat sakd_v1[`i',2] = sakd_v[`i'-1,2]
	mat sakd_v1[`i',3] = sakd_v[`i'-1,3]
	mat sakd_v1[`i',4] = sakd_v[`i'-1,4]
	mat sakd_v1[1,`i'] = sakd_v[1,`i'-1]
	mat sakd_v1[2,`i'] = sakd_v[2,`i'-1]
	mat sakd_v1[3,`i'] = sakd_v[3,`i'-1]
	mat sakd_v1[4,`i'] = sakd_v[4,`i'-1]
}
forvalues i = 1/10{
	mat sakd_v1[6,`i'] = 0
}
forvalues i = 1/10{
	mat sakd_v1[`i',6] = 0
}

mat colnames sakd_b1 = "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd" "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  "Ds_pre5_kd" 
mat colnames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd" "Ds_pre3_kd" "Ds_pre4_kd"  "Ds_pre5_kd" 
mat rownames sakd_v1 =  "Ds_post0_kd" "Ds_post1_kd" "Ds_post2_kd" "Ds_post3_kd" "Ds_post4_kd"  "Ds_pre1_kd" "Ds_pre2_kd"   "Ds_pre3_kd" "Ds_pre4_kd" "Ds_pre5_kd" 

event_plot sakd_b1#sakd_v1,   graph_opt(xtitle("Periods since the event") ///
ytitle("Average causal effect") xlabel(-5(1)4,nogrid) title("Blood donor eligibility rate")  ///
ylabel(-0.1(0.05)0.1,nogrid) ///
xline(-1, lcolor(gs8) lpattern(dash)) ///
yline(0, lcolor(gs8)) graphregion(color(white)) ///
		bgcolor(white) ylabel(, angle(horizontal)) ///
name(SA, replace)) stub_lag(Ds_post#_kd) stub_lead(Ds_pre#_kd) together  ciplottype(rcap) ///
lag_opt1(msymbol(Sh) color(stblue*0.6)) lag_ci_opt1(color(stblue*0.9)  ) 


*=====Callaway & SantAnna=====*
use "E:\Blood donation\DiD\data_city.dta", clear
replace treat_year=0 if treat_year==.
 *Total count of blood donations
csdid ln_sum  , ivar (city) time(year) gvar (treat_year) method(dripw )    cov(lnpop lnGDP lnstudent)
estat event, window (-5 4)  estore(cs) // 
csdid_plot, style(rcap ) title (Total count of blood donations) ylabel(-0.2(0.1)0.2,nogrid)  xlabel(-5(1)4,nogrid)
estat pretrend
*Count of whole blood donations
csdid lntbl_pop , ivar(city) time(year) gvar(treat_year) method(dripw)   notyet  cov(lnpop lnGDP lnstudent)
estat event, window (-5 4)  estore(csw) //
csdid_plot, style(rcap) title (Count of whole blood donations)  ylabel(-0.2(0.1)0.2,nogrid)  xlabel(-5(1)4,nogrid)
estat pretrend
*Blood donor eligibility rate
csdid eli_rate  , ivar (city) time(year) gvar (treat_year) method(dripw )   notyet cov(lnpop lnGDP lnstudent)
estat event, window (-5 4)  estore(cse) // 
csdid_plot, style(rcap ) title (Blood donor eligibility rate) ylabel(-0.1(0.05)0.1,nogrid)  xlabel(-5(1)4,nogrid)
estat pretrend
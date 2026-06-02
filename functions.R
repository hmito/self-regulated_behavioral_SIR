require("tidyverse")
Rcpp::sourceCpp("functions.cpp")

wno.origin = as.Date("2018-01-01")
date_to_wno = function(Date){
	floor(as.integer(Date-wno.origin)/7) + 1
}
ymd_to_wno = function(year,month,day){
	date_to_wno(as.Date(sprintf("%d-%02d-%02d",year,month,day)))
}
yw_to_wno = function(year,week){
	date_to_wno(as.Date(sprintf("%d-01-04",year)) )-1 + week
}
wno_to_date = function(wno){
	return(data.frame(from=as.Date(wno.origin+7*(wno-1)),to=as.Date(wno.origin+7*(wno-1)+6)))
}
wno_to_start_date = function(wno){
	return(as.Date(wno.origin+7*(wno-1)))
}
estimate_full = function(population, wno_beg, wno_end, weekly_cases , stringency_index , absolute_humidity, infection_to_report, google_mobility, trial_len){
	# create buffer for best parameter
	best = list()
	i = 1
	evalmap=NULL
	for(tau in seq(1,60,by=1)){
		for(rho in seq(1,28,by=1)){
			best = c(best,list(list(tau=tau,rho=rho,trial=0,ans = NULL,evals = list(eval=1e10))))
			evalmap = rbind(evalmap,data.frame(i=i,tau=tau,rho=rho,eval=1e10))
			i = i+1
		}
	}
	
	# parameter estimation
	i = 1
	for(tau in seq(1,60,by=1)){
		for(rho in seq(1,28,by=1)){
			best.ans = NULL
			best.evals = list(eval=1e10)
			best.update = logical(trial_len)
			for(trial in 1:length(best.update)){
				epsilon = 1/3.5
				gamma = 1/3.7
				beta0 = runif(1,0.10,0.40)
				p = runif(1,0.5,3)
				n = runif(1,1,6)
				ka = 10^runif(1,-4,0)
				kb = 10^runif(1,-10,-5)
				i0=1/population
				ha = 10^runif(1,-10,-2)
				hb = 10^runif(1,-10,-4)
				
				ans = SI_optim_Ox5_full_ls(
					tau,rho, beta0,epsilon,gamma, p,n, ka, kb,ha, hb, i0, 
					stringency_index,infection_to_report,absolute_humidity,google_mobility,
					weekly_cases, population,10,28,100000,1e-12)
				prm = ans$prm
				ans = SI_optim_Ox5_full(
					tau,rho,prm$beta0,epsilon,gamma, prm$p,prm$n,prm$ka,prm$kb,prm$ha, prm$hb, prm$I0,
					stringency_index,infection_to_report,absolute_humidity,google_mobility,
					weekly_cases, population,10,28,100000,1e-12)
				prm = ans$prm
				evals = SI_eval_Ox5(
					prm$tau,prm$rho,prm$beta0,prm$epsilon,prm$gamma,prm$p,prm$n,prm$ka,prm$kb,prm$ha, prm$hb, prm$ga,prm$I0,
					stringency_index,infection_to_report,absolute_humidity,google_mobility,
					weekly_cases, population,10,28)
				best.update[trial] = evals$eval
				
				if(length(evals$eval)==0){
					evals$eval = NA
				}
				
				if(is.na(evals$eval)){
					next
				}
				
				if(best.evals$eval>evals$eval){
					best.ans = ans
					best.evals = evals
				}
			}
			dat.this = list(ans=best.ans,evals =best.evals, update=best.update)
			
			best[[i]]$trial = trial
			
			if(best[[i]]$evals$eval>dat.this$evals$eval){
				best[[i]]$ans = dat.this$ans
				best[[i]]$evals = dat.this$evals
				evalmap$eval[i] = dat.this$evals$eval
			}
			
			i = i+1
		}
	}
	
	OxRDS = list(evalmap=evalmap, best=best)
	RealCaseWno = rep((wno_beg:(wno_end-1)),times = weekly_cases)
	
	# run bootstrap for estimating confidence interval
	boot_df = NULL
	for(trial in 1:10000){
		BootCaseWno = sample(RealCaseWno,size=length(RealCaseWno),replace = TRUE)
		BCase = data.frame(wno=BootCaseWno)|>
			dplyr::group_by(wno)|>dplyr::summarise(boot_case=dplyr::n())|>
			dplyr::full_join(data.frame(wno=wno_beg:(wno_end-1)),by="wno",keep=FALSE)|>
			tidyr::replace_na(list(boot_case = 0))
		
		best.ans = NULL
		best.evals = list(eval=1e10)
		for(tau in seq(1,60,by=1)){
			for(rho in seq(1,28,by=1)){
				Best_this_i = OxRDS$evalmap|>dplyr::filter(tau==.env$tau & rho==.env$rho)|>pull(i)
				prm = OxRDS$best[[Best_this_i]]$ans$prm 
				ans = SI_optim_Ox5_full(
					prm$tau,prm$rho,prm$beta0,prm$epsilon,prm$gamma, prm$p,prm$n,prm$ka,prm$kb,prm$ha, prm$hb, prm$I0,
					stringency_index,infection_to_report,absolute_humidity,google_mobility,
					BCase$boot_case, population,10,28,100000,1e-12)
				prm = ans$prm
				evals = SI_eval_Ox5(
					prm$tau,prm$rho,prm$beta0,prm$epsilon,prm$gamma,prm$p,prm$n,prm$ka,prm$kb,prm$ha, prm$hb, prm$ga,prm$I0,
					stringency_index,infection_to_report,absolute_humidity,google_mobility,
					BCase$boot_case, population,10,28)
				
				if(length(evals$eval)==0){
					evals$eval = NA
				}
				
				if(is.na(evals$eval)){
					next
				}
				
				if(best.evals$eval>evals$eval){
					best.ans = ans
					best.evals = evals
				}
			}
		}
		
		estimation = data.frame(matrix(best.evals$est,nrow=1))
		names(estimation) = sprintf("wno%d",wno_beg:(wno_end-1))
		boot_df = rbind(boot_df,cbind(data.frame(eval = best.evals$eval),as.data.frame(best.ans$prm),estimation))
	}
	
	return(list(data = OxRDS, bootstrap = boot_df))
}
estimate_gm = function(population, wno_beg, wno_end, weekly_cases , stringency_index , absolute_humidity, infection_to_report, google_mobility, trial_len){
	# create buffer for best parameter
	best = NULL
	best.ans = NULL
	best.evals = list(eval=1e10)
	best.update = logical(trial_len)
	for(trial in 1:length(best.update)){
		epsilon = 1/3.5
		gamma = 1/3.7
		beta0 = runif(1,0.10,0.40)
		ga = 10^runif(1,-1.5,0.5)
		i0 = 1/population
		
		ans = SI_optim_Ox5_gm_ls(
			beta0,epsilon,gamma,ga, i0,
			stringency_index,infection_to_report,absolute_humidity,google_mobility,
			weekly_cases, population,10,28,100000,1e-12)
		prm = ans$prm
		ans = SI_optim_Ox5_gm(
			prm$beta0,epsilon,gamma,prm$ga,prm$I0,
			stringency_index,infection_to_report,absolute_humidity,google_mobility,
			weekly_cases, population,10,28,100000,1e-12)
		prm = ans$prm
		evals = SI_eval_Ox5(
			prm$tau,prm$rho,prm$beta0,prm$epsilon,prm$gamma,prm$p,prm$n,prm$ka,prm$kb,prm$ha, prm$hb, prm$ga,prm$I0,
			stringency_index,infection_to_report,absolute_humidity,google_mobility,
			weekly_cases, population,10,28)
		best.update[trial] = evals$eval
		
		if(length(evals$eval)==0){
			evals$eval = NA
		}
		
		if(is.na(evals$eval)){
			next
		}
		
		if(best.evals$eval>evals$eval){
			best.ans = ans
			best.evals = evals
		}
		dat.this = list(ans=best.ans,evals =best.evals, update=best.update)
		if(is.null(best)){
			best = dat.this
			best$trial=trial
		}
		best$trial = trial
		
		if(best$evals$eval>dat.this$evals$eval){
			best$ans = dat.this$ans
			best$evals = dat.this$evals
		}
	}
	
	OxRDS = best
	RealCaseWno = rep((wno_beg:(wno_end-1)),times = weekly_cases)
	
	# run bootstrap for estimating confidence interval
	boot_df = NULL
	for(trial in 1:10000){
		BootCaseWno = sample(RealCaseWno,size=length(RealCaseWno),replace = TRUE)
		BCase = data.frame(wno=BootCaseWno)|>
			dplyr::group_by(wno)|>dplyr::summarise(boot_case=dplyr::n())|>
			dplyr::full_join(data.frame(wno=wno_beg:(wno_end-1)),by="wno",keep=FALSE)|>
			tidyr::replace_na(list(boot_case = 0))
		
		best.ans = NULL
		best.evals = list(eval=1e10)
		
		prm = OxRDS$ans$prm 
		ans = SI_optim_Ox5_gm(
			prm$beta0,prm$epsilon,prm$gamma, prm$ga, prm$I0,
			stringency_index,infection_to_report,absolute_humidity,google_mobility,
			BCase$boot_case, population,10,28,100000,1e-12)
		prm = ans$prm
		evals = SI_eval_Ox5(
			prm$tau,prm$rho,prm$beta0,prm$epsilon,prm$gamma,prm$p,prm$n,prm$ka,prm$kb,prm$ha, prm$hb, prm$ga,prm$I0,
			stringency_index,infection_to_report,absolute_humidity,google_mobility,
			BCase$boot_case, population,10,28)
		
		estimation = data.frame(matrix(evals$est,nrow=1))
		names(estimation) = sprintf("wno%d",wno_beg:(wno_end-1))
		boot_df = rbind(boot_df,cbind(data.frame(eval = evals$eval),as.data.frame(ans$prm),estimation))
	}
	
	return(list(data = OxRDS, bootstrap = boot_df))
}
estimate_nb = function(population, wno_beg, wno_end, weekly_cases , stringency_index , absolute_humidity, infection_to_report, google_mobility, trial_len){
	# create buffer for best parameter
	best = list()
	i = 1
	evalmap=NULL
	for(rho in seq(1,28,by=1)){
		best = c(best,list(list(rho=rho,trial=0,ans = NULL,evals = list(eval=1e10))))
		evalmap = rbind(evalmap,data.frame(i=i,rho=rho,eval=1e10))
		i = i+1
	}
	
	# parameter estimation
	i = 1
	for(rho in seq(1,28,by=1)){
		best.ans = NULL
		best.evals = list(eval=1e10)
		best.update = logical(trial_len)
		for(trial in 1:length(best.update)){
			epsilon = 1/3.5
			gamma = 1/3.7
			beta0 = runif(1,0.10,0.40)
			i0=1/population
			ha = 10^runif(1,-10,-2)
			hb = 10^runif(1,-10,-4)
			
			ans = SI_optim_Ox5_nb_ls(
				rho, beta0,epsilon,gamma, ha, hb, i0, 
				stringency_index,infection_to_report,absolute_humidity,google_mobility,
				weekly_cases, population,10,28,100000,1e-12)
			prm = ans$prm
			ans = SI_optim_Ox5_nb(
				rho,prm$beta0,epsilon,gamma, prm$ha, prm$hb, prm$I0,
				stringency_index,infection_to_report,absolute_humidity,google_mobility,
				weekly_cases, population,10,28,100000,1e-12)
			prm = ans$prm
			evals = SI_eval_Ox5(
				prm$tau,prm$rho,prm$beta0,prm$epsilon,prm$gamma,prm$p,prm$n,prm$ka,prm$kb,prm$ha, prm$hb, prm$ga,prm$I0,
				stringency_index,infection_to_report,absolute_humidity,google_mobility,
				weekly_cases, population,10,28)
			best.update[trial] = evals$eval
			
			if(length(evals$eval)==0){
				evals$eval = NA
			}
			
			if(is.na(evals$eval)){
				next
			}
			
			if(best.evals$eval>evals$eval){
				best.ans = ans
				best.evals = evals
			}
		}
		dat.this = list(ans=best.ans,evals =best.evals, update=best.update)
		
		best[[i]]$trial = trial
		
		if(best[[i]]$evals$eval>dat.this$evals$eval){
			best[[i]]$ans = dat.this$ans
			best[[i]]$evals = dat.this$evals
			evalmap$eval[i] = dat.this$evals$eval
		}
		
		i = i+1
	}
	
	OxRDS = list(evalmap=evalmap, best=best)
	RealCaseWno = rep((wno_beg:(wno_end-1)),times = weekly_cases)
	
	# run bootstrap for estimating confidence interval
	boot_df = NULL
	for(trial in 1:10000){
		BootCaseWno = sample(RealCaseWno,size=length(RealCaseWno),replace = TRUE)
		BCase = data.frame(wno=BootCaseWno)|>
			dplyr::group_by(wno)|>dplyr::summarise(boot_case=dplyr::n())|>
			dplyr::full_join(data.frame(wno=wno_beg:(wno_end-1)),by="wno",keep=FALSE)|>
			tidyr::replace_na(list(boot_case = 0))
		
		best.ans = NULL
		best.evals = list(eval=1e10)
		for(rho in seq(1,28,by=1)){
			Best_this_i = OxRDS$evalmap|>dplyr::filter(rho==.env$rho)|>pull(i)
			prm = OxRDS$best[[Best_this_i]]$ans$prm 
			ans = SI_optim_Ox5_nb(
				prm$rho,prm$beta0,prm$epsilon,prm$gamma, prm$ha, prm$hb, prm$I0,
				stringency_index,infection_to_report,absolute_humidity,google_mobility,
				BCase$boot_case, population,10,28,100000,1e-12)
			prm = ans$prm
			evals = SI_eval_Ox5(
				prm$tau,prm$rho,prm$beta0,prm$epsilon,prm$gamma,prm$p,prm$n,prm$ka,prm$kb,prm$ha, prm$hb, prm$ga,prm$I0,
				stringency_index,infection_to_report,absolute_humidity,google_mobility,
				BCase$boot_case, population,10,28)
			
			if(length(evals$eval)==0){
				evals$eval = NA
			}
			
			if(is.na(evals$eval)){
				next
			}
			
			if(best.evals$eval>evals$eval){
				best.ans = ans
				best.evals = evals
			}
		}
		
		estimation = data.frame(matrix(best.evals$est,nrow=1))
		names(estimation) = sprintf("wno%d",wno_beg:(wno_end-1))
		boot_df = rbind(boot_df,cbind(data.frame(eval = best.evals$eval),as.data.frame(best.ans$prm),estimation))
	}
	
	
	return(list(data = OxRDS, bootstrap = boot_df))
}
save_plot = function (plotexpr, filename, width = 4, height = 3, ppi = 300, ...) {
	ext = hmRLib::file.ext(filename)
	if (ext == "png") {
		png(filename, width = width, height = height, units = "in", 
			res = ppi)
		par(...)
		eval(plotexpr)
		dev.off()
	}else if (ext == "pdf") {
		pdf(filename, width = width, height = height)
		par(...)
		eval(plotexpr)
		dev.off()
	}else if (ext == "eps") {
		par(...)
		eval(plotexpr)
		dev.copy2eps(filename, width = width, height = height)
		dev.off()
	}
	else {
		warning(sprintf("fail to finde plot mode \"%s\" in save_plot", 
						ext))
	}
	return(plotexpr)
}
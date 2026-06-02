// [[Rcpp::plugins(cpp20)]]   

#include <Rcpp.h>
#include <cmath>
#include <numeric>
#include <algorithm>
#include <iterator>
#include "hmLib/numeric/nelder_mead_minima.hpp"
#include "hmLib/exceptions.hpp"
using namespace Rcpp;
struct poisson_nloglk{
	template<typename input_obs_range, typename input_est_range>
	double value(input_obs_range&& ObsRange, input_est_range&& EstRange)const{
		return var_value(ObsRange,EstRange) +con_value(ObsRange);
	}
	template<typename input_obs_range>
	double con_value(input_obs_range&& ObsRange)const{
		double base_nloglk = 0.0;
		for(auto ObsVal: ObsRange){
			for(unsigned int i= 2; i<ObsVal; ++i){
				base_nloglk += std::log(i);
			}
		}
		return base_nloglk;
	}
	template<typename input_obs_range, typename input_est_range>
	double var_value(input_obs_range&& ObsRange, input_est_range&& EstRange)const{
		return operator()(std::forward<input_obs_range>(ObsRange),std::forward<input_est_range>(EstRange));
	}
	template<typename input_obs_range, typename input_est_range>
	double operator()(input_obs_range&& ObsRange, input_est_range&& EstRange)const{
		double nloglk = 0.0;

		auto ObsBeg = std::begin(ObsRange);
		auto ObsEnd = std::end(ObsRange);
		auto EstBeg = std::begin(EstRange);
		auto EstEnd = std::end(EstRange);

		while(ObsBeg!=ObsEnd && EstBeg!=EstEnd){
			nloglk += (*EstBeg)-(*ObsBeg)*log(*EstBeg);
			++EstBeg;
			++ObsBeg;
		}
		return nloglk;
	}
	template<typename input_obs_range, typename input_est_range,typename output_iterator>
	double operator()(input_obs_range&& ObsRange, input_est_range&& EstRange, output_iterator out)const{
		double nloglk = 0.0;

		auto ObsBeg = std::begin(ObsRange);
		auto ObsEnd = std::end(ObsRange);
		auto EstBeg = std::begin(EstRange);
		auto EstEnd = std::end(EstRange);

		while(ObsBeg!=ObsEnd && EstBeg!=EstEnd){
			double val = (*EstBeg)-(*ObsBeg)*log(*EstBeg);
			*out++ = val;
			nloglk += val;
			++EstBeg;
			++ObsBeg;
		}
		return nloglk;
	}
	template<typename input_obs_range, typename input_est_range,typename output_iterator>
	double value(input_obs_range&& ObsRange, input_est_range&& EstRange, output_iterator out)const{
		double nloglk = 0.0;

		auto ObsBeg = std::begin(ObsRange);
		auto ObsEnd = std::end(ObsRange);
		auto EstBeg = std::begin(EstRange);
		auto EstEnd = std::end(EstRange);

		while(ObsBeg!=ObsEnd && EstBeg!=EstEnd){
			double val = (*EstBeg)-(*ObsBeg)*log(*EstBeg);
			double base_val = 0.0;
			for(unsigned int i= 2; i<(*ObsBeg); ++i){
				base_val += std::log(i);
			}
			*out++ = val+base_val;
			nloglk += val+base_val;
			++EstBeg;
			++ObsBeg;
		}
		return nloglk;
	}
};
struct minimize_squared{
	template<typename input_obs_range, typename input_est_range>
	double operator()(input_obs_range&& ObsRange, input_est_range&& EstRange)const{
		double nloglk = 0.0;

		auto ObsBeg = std::begin(ObsRange);
		auto ObsEnd = std::end(ObsRange);
		auto EstBeg = std::begin(EstRange);
		auto EstEnd = std::end(EstRange);

		while(ObsBeg!=ObsEnd && EstBeg!=EstEnd){
			nloglk += ((*EstBeg)-(*ObsBeg))*((*EstBeg)-(*ObsBeg));
			++EstBeg;
			++ObsBeg;
		}
		return nloglk;
	}
	template<typename input_obs_range, typename input_est_range,typename output_iterator>
	double operator()(input_obs_range&& ObsRange, input_est_range&& EstRange, output_iterator out)const{
		double nloglk = 0.0;

		auto ObsBeg = std::begin(ObsRange);
		auto ObsEnd = std::end(ObsRange);
		auto EstBeg = std::begin(EstRange);
		auto EstEnd = std::end(EstRange);

		while(ObsBeg!=ObsEnd && EstBeg!=EstEnd){
			double val = ((*EstBeg)-(*ObsBeg))*((*EstBeg)-(*ObsBeg));
			*out++ = val;
			nloglk += val;
			++EstBeg;
			++ObsBeg;
		}
		return nloglk;
	}
	template<typename input_obs_range, typename input_est_range>
	double value(input_obs_range&& ObsRange, input_est_range&& EstRange)const{
		return operator()(std::forward<input_obs_range>(ObsRange),std::forward<input_est_range>(EstRange));
	}
	template<typename input_obs_range, typename input_est_range,typename output_iterator>
	double value(input_obs_range&& ObsRange, input_est_range&& EstRange, output_iterator out)const{
		return operator()(std::forward<input_obs_range>(ObsRange),std::forward<input_est_range>(EstRange),out);
	}
};
struct SIdata{
	std::vector<double> S;
	std::vector<double> E;
	std::vector<double> I;
	std::vector<double> J;
	std::vector<double> C;
	
	std::vector<double> Environment;
	std::vector<double> Intervention;
	std::vector<double> Behaviour;
	std::vector<double> Mobility;
	std::vector<double> beta;
	void reserve(unsigned int size){
		S.reserve(size);
		E.reserve(size);
		I.reserve(size);
		J.reserve(size);
		C.reserve(size);
		K.reserve(size);
		Environment.reserve(size);
		Intervention.reserve(size);
		Behaviour.reserve(size);
		Mobility.reserve(size);
		beta.reserve(size);
	}
	void record(double S_, double E_, double I_, double J_,double C_,double K_, double Environment_,double Intervention_, double Behaviour_, double Mobility_, double beta_){
		S.push_back(S_);
		E.push_back(E_);
		I.push_back(I_);
		J.push_back(J_);
		C.push_back(C_);
		K.push_back(K_);
		Environment.push_back(Environment_);
		Intervention.push_back(Intervention_);
		Behaviour.push_back(Behaviour_);
		Mobility.push_back(Mobility_);
		beta.push_back(beta_);
	}
};

std::vector<double> weeklyCfromSI(const SIdata& SI, double totalpop,unsigned int prefitdays){
	std::vector<double> weeklyC((SI.C.size()-1-prefitdays)/7, 0.0);
	for(unsigned int i = 0; i< weeklyC.size(); ++i){
		for(unsigned int j =0; j<7; ++j){
			weeklyC[i] += SI.C[i*7 + j+prefitdays];
		}
		weeklyC[i] *= totalpop;
	}
  	return weeklyC;
}

SIdata generateSIdata_Ox5(unsigned int tau, unsigned int rho,
	double beta0, double epsilon, double gamma, double p, double n, double ka, double kb, double ha, double hb, double ga, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	unsigned int step_per_day, unsigned int maxdays){
	SIdata data;

	data.reserve(maxdays+1);

	double dt = 1.0/step_per_day;

	double S = 1-I0;
	double E = 0;
	double I = I0;

	double C_sum = 0;
	double OxSI_sum = 0;

	double beta = beta0;

	hmLib_assert_any(OxfordSI.size() == maxdays+1+28, "OxfordSI size must be equal to maxdays + 1+ 28 for pre-observation period");
	hmLib_assert_any(AbsHumidity.size() == maxdays+1, "AbsHumidity size must be equal to maxdays+1");
	hmLib_assert_any(GoogleMobility.size() == maxdays+1, "GoogleMobility size must be equal to maxdays+1");

	for(unsigned int i =0; i <= maxdays*step_per_day; ++i){
		if(i%step_per_day == 0){
			unsigned int day = i/step_per_day;

			// new infection cases in the focal day
			double J = 0.0;
			if(data.S.size() == 0){
				// initial day
				J = I0;
			}else{
				J = data.S.back() - S;
			}

			// calculate new reported cases
			double C = J*ICdelay[0];
			for(unsigned int delay = 1; delay<ICdelay.size(); ++delay){
				if(day < delay){
					break;
				}
				C += data.J[day - delay] * ICdelay[delay];
			}
			C_sum += C;
			double K = ka*C_sum + kb;

			// past reported cases for decision-making
			double C_tau = 0;
			double K_tau = 0;
			if(day < tau){
				C_tau = 0;
				K_tau = kb;
			}else{
				if(tau == 0){
					C_tau = C;
					K_tau = K;
				}else{
					C_tau = data.C[day - tau];
					K_tau = data.K[day - tau];
				}
			}

			double Behaviour = (1 - p*(std::pow(C_tau,n)/ (std::pow(K_tau,n) + std::pow(C_tau,n))));
			if(p==0) Behaviour = 1.0;
			//double Behaviour_hb = 1 - (std::pow(kc,n) + std::pow(C_tau,n))/(std::pow(K,n) + std::pow(C_tau,n));

			double OxSI = 0;
			if(day < rho){
				OxSI = 0;
			}else{
				OxSI = OxfordSI[day-rho+28];
			}
			OxSI_sum += OxSI;
			double Intervention = std::exp(- ha/(1 + hb*OxSI_sum)*OxSI);
			if(ha==0) Intervention = 1.0;
			//double Intervention_hb = 1 - (1-Intervention)/(1-std::exp(- ha/(1)*OxSI));

			double Mobility = std::exp(- ga*(1.0 - GoogleMobility[day]/100.0));
			if(ga==0) Mobility = 1.0;

			double Environment = std::exp(- 0.02*AbsHumidity[day]);

			beta = std::max(0.0, beta0*Environment*Intervention*Behaviour*Mobility);

			data.record(S,E,I,J,C,K,Environment,Intervention,Behaviour,Mobility,beta);
		}

		double dS = - beta * S * I;
		double dE = beta * S * I  - epsilon*I;
		double dI = epsilon*E - gamma*I;

		S += dS*dt;
		E += dE*dt;
		I += dI*dt;
	}

	return data;
}

// [[Rcpp::export]]
Rcpp::List SI_run_Ox5(unsigned int tau, unsigned int rho,
	double beta0, double epsilon, double gamma, double p, double n, double ka, double kb, double ha, double hb, double ga, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	unsigned int step_per_day, unsigned int maxdays){
	SIdata SI = generateSIdata_Ox5(tau, rho,
		beta0, epsilon, gamma, p, n, ka, kb, ha, hb, ga, I0,
		OxfordSI,ICdelay,AbsHumidity,GoogleMobility,
		step_per_day, maxdays);

	return Rcpp::List::create(
		Rcpp::Named("S") =Rcpp::NumericVector(SI.S.begin(),SI.S.end()),
		Rcpp::Named("E") =Rcpp::NumericVector(SI.E.begin(),SI.E.end()),
		Rcpp::Named("I") =Rcpp::NumericVector(SI.I.begin(),SI.I.end()),
		Rcpp::Named("J") =Rcpp::NumericVector(SI.J.begin(),SI.J.end()),
		Rcpp::Named("C") =Rcpp::NumericVector(SI.C.begin(),SI.C.end()),
		Rcpp::Named("K") =Rcpp::NumericVector(SI.K.begin(),SI.K.end()),
		Rcpp::Named("Environment") =Rcpp::NumericVector(SI.Environment.begin(),SI.Environment.end()),
		Rcpp::Named("Intervention") =Rcpp::NumericVector(SI.Intervention.begin(),SI.Intervention.end()),
		Rcpp::Named("Behaviour") =Rcpp::NumericVector(SI.Behaviour.begin(),SI.Behaviour.end()),
		Rcpp::Named("Mobility") =Rcpp::NumericVector(SI.Mobility.begin(),SI.Mobility.end()),
		Rcpp::Named("beta") =Rcpp::NumericVector(SI.beta.begin(),SI.beta.end())
	);
}

// [[Rcpp::export]]
Rcpp::List SI_eval_Ox5(unsigned int tau, unsigned int rho,
	double beta0, double epsilon, double gamma, double p, double n, double ka, double kb, double ha, double hb, double ga, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays){

	SIdata SI = generateSIdata_Ox5(tau, rho,
		beta0, epsilon, gamma, p, n, ka, kb, ha, hb, ga, I0,
		OxfordSI,ICdelay,AbsHumidity,GoogleMobility,
		step_per_day, (realC.size()*7+prefitdays));

	auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

	//hmLib::math::minimize_squared Evaluator;
	hmLib::math::poisson_nloglk Evaluator;
	double nloglk = Evaluator.value(realC, predC);

	std::vector<double> t;
	for(int i =0; i<= (realC.size()*7+prefitdays); ++i){
		t.push_back(static_cast<int>(i-prefitdays)/7.0);
	}

	return Rcpp::List::create(
		Rcpp::Named("eval") = nloglk,
		Rcpp::Named("obs") = Rcpp::NumericVector(realC.begin(), realC.end()),
		Rcpp::Named("est") =Rcpp::NumericVector(predC.begin(),predC.end()),
		Rcpp::Named("t") =Rcpp::NumericVector(t.begin(),t.end()),
		Rcpp::Named("S") =Rcpp::NumericVector(SI.S.begin(),SI.S.end()),
		Rcpp::Named("E") =Rcpp::NumericVector(SI.E.begin(),SI.E.end()),
		Rcpp::Named("I") =Rcpp::NumericVector(SI.I.begin(),SI.I.end()),
		Rcpp::Named("J") =Rcpp::NumericVector(SI.J.begin(),SI.J.end()),
		Rcpp::Named("C") =Rcpp::NumericVector(SI.C.begin(),SI.C.end()),
		Rcpp::Named("K") =Rcpp::NumericVector(SI.K.begin(),SI.K.end()),
		Rcpp::Named("Environment") =Rcpp::NumericVector(SI.Environment.begin(),SI.Environment.end()),
		Rcpp::Named("Intervention") =Rcpp::NumericVector(SI.Intervention.begin(),SI.Intervention.end()),
		Rcpp::Named("Behaviour") =Rcpp::NumericVector(SI.Behaviour.begin(),SI.Behaviour.end()),
		Rcpp::Named("Mobility") =Rcpp::NumericVector(SI.Mobility.begin(),SI.Mobility.end()),
		Rcpp::Named("beta") =Rcpp::NumericVector(SI.beta.begin(),SI.beta.end())
	);
}

template<typename evaluator>
Rcpp::List SI_optim_Ox5_full_general( unsigned int tau, unsigned int rho,
	double beta0, double epsilon, double gamma, double p, double n, double ka, double kb, double ha, double hb, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){

	std::vector<double> prm = {std::log(beta0), std::log(p), std::log(n), std::log(ka), std::log(kb),  std::log(ha), std::log(hb), std::log(I0)};

	auto eval = [&](const std::vector<double>& prms){
		SIdata SI = generateSIdata_Ox5(tau, rho,
			std::exp(prms[0]), epsilon, gamma, std::exp(prms[1]), std::exp(prms[2]), std::exp(prms[3]), std::exp(prms[4]), std::exp(prms[5]), std::exp(prms[6]), 0.0, std::exp(prms[7]),
			OxfordSI,ICdelay,AbsHumidity,GoogleMobility,
			step_per_day, (realC.size()*7+prefitdays));
		auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

		//hmLib::math::minimize_squared Evaluator;
		//hmLib::math::poisson_nloglk Evaluator;
		evaluator Evaluator;
		double nloglk = Evaluator(realC, predC);

		return nloglk;
	};

	auto ans = hmLib::numeric::nelder_mead_minima(eval, std::move(prm), 1e-2,1e-3, max_trial, acc, acc);
	auto min_itr = ans.state.minima();

	return Rcpp::List::create(Rcpp::Named("success") = ans.success(), Rcpp::Named("count") = ans.count,
		Rcpp::Named("var_eval") = min_itr->e,
		Rcpp::Named("prm") = Rcpp::List::create(
			Rcpp::Named("tau") = tau,
			Rcpp::Named("rho") = rho,
			Rcpp::Named("beta0") = std::exp(min_itr->v[0]),
			Rcpp::Named("epsilon") = epsilon,
			Rcpp::Named("gamma") = gamma,
			Rcpp::Named("p") =  std::exp(min_itr->v[1]),
			Rcpp::Named("n") = std::exp(min_itr->v[2]),
			Rcpp::Named("ka") = std::exp(min_itr->v[3]),
			Rcpp::Named("kb") = std::exp(min_itr->v[4]),
			Rcpp::Named("ha") = std::exp(min_itr->v[5]),
			Rcpp::Named("hb") = std::exp(min_itr->v[6]),
			Rcpp::Named("ga") = 0.0,
			Rcpp::Named("I0") = std::exp(min_itr->v[7])
		)
	);
}

// [[Rcpp::export]]
Rcpp::List SI_optim_Ox5_full_ls(unsigned int tau, unsigned int rho,
	double beta0, double epsilon, double gamma, double p, double n, double ka, double kb, double ha, double hb, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	return SI_optim_Ox5_full_general<hmLib::math::minimize_squared>(tau, rho,
		beta0, epsilon, gamma, p, n, ka, kb, ha, hb, I0,
		OxfordSI, ICdelay, AbsHumidity, GoogleMobility,
		realC, totalpop, step_per_day, prefitdays,
		max_trial, acc);
}

// [[Rcpp::export]]
Rcpp::List SI_optim_Ox5_full(unsigned int tau, unsigned int rho,
	double beta0, double epsilon, double gamma, double p, double n, double ka, double kb, double ha, double hb, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	return SI_optim_Ox5_full_general<hmLib::math::poisson_nloglk>(tau, rho,
		beta0, epsilon, gamma, p, n, ka, kb, ha, hb, I0,
		OxfordSI, ICdelay, AbsHumidity, GoogleMobility,
		realC, totalpop, step_per_day, prefitdays,
		max_trial, acc);
}

template<typename evaluator>
Rcpp::List SI_optim_Ox5_nb_general(unsigned int rho,
	double beta0, double epsilon, double gamma, double ha, double hb, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){

	std::vector<double> prm = {std::log(beta0), std::log(ha), std::log(hb), std::log(I0)};

	auto eval = [&](const std::vector<double>& prms){
		SIdata SI = generateSIdata_Ox5(0, rho,
			std::exp(prms[0]), epsilon, gamma, 0, 1, 0, 1, std::exp(prms[1]), std::exp(prms[2]), 0.0, std::exp(prms[3]),
			OxfordSI,ICdelay,AbsHumidity,GoogleMobility,
			step_per_day, (realC.size()*7+prefitdays));
		auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

		evaluator Evaluator;
		double nloglk = Evaluator(realC, predC);

		return nloglk;
	};

	auto ans = hmLib::numeric::nelder_mead_minima(eval, std::move(prm), 1e-2,1e-3, max_trial, acc, acc);
	auto min_itr = ans.state.minima();

	return Rcpp::List::create(Rcpp::Named("success") = ans.success(), Rcpp::Named("count") = ans.count,
		Rcpp::Named("var_eval") = min_itr->e,
		Rcpp::Named("prm") = Rcpp::List::create(
			Rcpp::Named("tau") = 0,
			Rcpp::Named("rho") = rho,
			Rcpp::Named("beta0") = std::exp(min_itr->v[0]),
			Rcpp::Named("epsilon") = epsilon,
			Rcpp::Named("gamma") = gamma,
			Rcpp::Named("p") = 0.0,
			Rcpp::Named("n") = 1.0,
			Rcpp::Named("ka") = 0.0,
			Rcpp::Named("kb") = 1.0,
			Rcpp::Named("ha") = std::exp(min_itr->v[1]),
			Rcpp::Named("hb") = std::exp(min_itr->v[2]),
			Rcpp::Named("ga") = 0.0,
			Rcpp::Named("I0") = std::exp(min_itr->v[3])
		)
	);
}

// [[Rcpp::export]]
Rcpp::List SI_optim_Ox5_nb_ls(unsigned int rho,
	double beta0, double epsilon, double gamma, double ha, double hb, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	return SI_optim_Ox5_nb_general<hmLib::math::minimize_squared>(rho,
		beta0, epsilon, gamma, ha, hb, I0,
		OxfordSI, ICdelay, AbsHumidity, GoogleMobility,
		realC, totalpop, step_per_day, prefitdays,
		max_trial, acc);
}

// [[Rcpp::export]]
Rcpp::List SI_optim_Ox5_nb(unsigned int rho,
	double beta0, double epsilon, double gamma, double ha, double hb, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	return SI_optim_Ox5_nb_general<hmLib::math::poisson_nloglk>(rho,
		beta0, epsilon, gamma, ha, hb, I0,
		OxfordSI, ICdelay, AbsHumidity, GoogleMobility,
		realC, totalpop, step_per_day, prefitdays,
		max_trial, acc);
}

template<typename evaluator>
Rcpp::List SI_optim_Ox5_gm_general(
	double beta0, double epsilon, double gamma, double ga, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){

	std::vector<double> prm = {std::log(beta0), std::log(ga), std::log(I0)};

	auto eval = [&](const std::vector<double>& prms){
		SIdata SI = generateSIdata_Ox5(0, 0,
			std::exp(prms[0]), epsilon, gamma,  0, 1, 0, 1, 0, 0, std::exp(prms[1]), std::exp(prms[2]),
			OxfordSI,ICdelay,AbsHumidity,GoogleMobility,
			step_per_day, (realC.size()*7+prefitdays));
		auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

		evaluator Evaluator;
		double nloglk = Evaluator(realC, predC);

		return nloglk;
	};

	auto ans = hmLib::numeric::nelder_mead_minima(eval, std::move(prm), 1e-2,1e-3, max_trial, acc, acc);
	auto min_itr = ans.state.minima();

	return Rcpp::List::create(Rcpp::Named("success") = ans.success(), Rcpp::Named("count") = ans.count,
		Rcpp::Named("var_eval") = min_itr->e,
		Rcpp::Named("prm") = Rcpp::List::create(
			Rcpp::Named("tau") = 0,
			Rcpp::Named("rho") = 0,
			Rcpp::Named("beta0") = std::exp(min_itr->v[0]),
			Rcpp::Named("epsilon") = epsilon,
			Rcpp::Named("gamma") = gamma,
			Rcpp::Named("p") =  0.0,
			Rcpp::Named("n") = 1.0,
			Rcpp::Named("ka") = 0.0,
			Rcpp::Named("kb") = 1.0,
			Rcpp::Named("ha") = 0.0,
			Rcpp::Named("hb") = 0.0,
			Rcpp::Named("ga") = std::exp(min_itr->v[1]),
			Rcpp::Named("I0") = std::exp(min_itr->v[2])
		)
	);
}

// [[Rcpp::export]]
Rcpp::List SI_optim_Ox5_gm_ls(double beta0, double epsilon, double gamma, double ga, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	return SI_optim_Ox5_gm_general<minimize_squared>(
		beta0, epsilon, gamma, ga, I0,
		OxfordSI, ICdelay, AbsHumidity, GoogleMobility,
		realC, totalpop, step_per_day, prefitdays,
		max_trial, acc);
}

// [[Rcpp::export]]
Rcpp::List SI_optim_Ox5_gm(double beta0, double epsilon, double gamma, double ga, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	return SI_optim_Ox5_gm_general<poisson_nloglk>(
		beta0, epsilon, gamma, ga, I0,
		OxfordSI, ICdelay, AbsHumidity, GoogleMobility,
		realC, totalpop, step_per_day, prefitdays,
		max_trial, acc);
}


template<typename evaluator>
Rcpp::List SI_optim_Ox5_gmfix_general(
	double beta0, double epsilon, double gamma, double ga, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){

	std::vector<double> prm = {std::log(beta0), std::log(I0)};

	auto eval = [&](const std::vector<double>& prms){
		SIdata SI = generateSIdata_Ox5(0, 0,
			std::exp(prms[0]), epsilon, gamma,  0, 1, 0, 1, 0, 0, ga, std::exp(prms[1]),
			OxfordSI,ICdelay,AbsHumidity,GoogleMobility,
			step_per_day, (realC.size()*7+prefitdays));
		auto predC = weeklyCfromSI(SI, totalpop, prefitdays);

		//minimize_squared Evaluator;
		//poisson_nloglk Evaluator;
		evaluator Evaluator;
		double nloglk = Evaluator(realC, predC);

		return nloglk;
	};

	auto ans = hmLib::numeric::nelder_mead_minima(eval, std::move(prm), 1e-2,1e-3, max_trial, acc, acc);
	auto min_itr = ans.state.minima();

	return Rcpp::List::create(Rcpp::Named("success") = ans.success(), Rcpp::Named("count") = ans.count,
		Rcpp::Named("var_eval") = min_itr->e,
		Rcpp::Named("prm") = Rcpp::List::create(
			Rcpp::Named("tau") = 0,
			Rcpp::Named("rho") = 0,
			Rcpp::Named("beta0") = std::exp(min_itr->v[0]),
			Rcpp::Named("epsilon") = epsilon,
			Rcpp::Named("gamma") = gamma,
			Rcpp::Named("p") =  0.0,
			Rcpp::Named("n") = 1.0,
			Rcpp::Named("ka") = 0.0,
			Rcpp::Named("kb") = 1.0,
			Rcpp::Named("ha") = 0.0,
			Rcpp::Named("hb") = 0.0,
			Rcpp::Named("ga") = ga,
			Rcpp::Named("I0") = std::exp(min_itr->v[1])
		)
	);
}

// [[Rcpp::export]]
Rcpp::List SI_optim_Ox5_gmfix_ls(double beta0, double epsilon, double gamma, double ga, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	return SI_optim_Ox5_gmfix_general<minimize_squared>(
		beta0, epsilon, gamma, ga, I0,
		OxfordSI, ICdelay, AbsHumidity, GoogleMobility,
		realC, totalpop, step_per_day, prefitdays,
		max_trial, acc);
}

// [[Rcpp::export]]
Rcpp::List SI_optim_Ox5_gmfix(double beta0, double epsilon, double gamma, double ga, double I0,
	Rcpp::NumericVector OxfordSI, Rcpp::NumericVector ICdelay, Rcpp::NumericVector AbsHumidity, Rcpp::NumericVector GoogleMobility,
	Rcpp::NumericVector realC, double totalpop, unsigned int step_per_day, unsigned int prefitdays,
	unsigned int max_trial, double acc){
	return SI_optim_Ox5_gmfix_general<poisson_nloglk>(
		beta0, epsilon, gamma, ga, I0,
		OxfordSI, ICdelay, AbsHumidity, GoogleMobility,
		realC, totalpop, step_per_day, prefitdays,
		max_trial, acc);
}

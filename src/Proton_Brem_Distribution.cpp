#include "Random.h"
#include "Proton_Brem_Distribution.h"
#include <math.h>
#include <iostream>
#include <functional>
#include "Integrator.h"
#include "branchingratios.h"
#include "constants.h"

#include <complex>
#include <cmath>

#include <iostream>

using std::complex;

using std::bind;
using std::cout;
using std::endl;
using namespace std::placeholders;
const double mp = MASS_PROTON;



complex<double> F_1_proton_baryonic(double q2, double kappa, double alD);
complex<double> F_1_proton(double);

double gu(double alD, double kappa){
    return sqrt(4*pi*alD)/3-2*kappa*sqrt(4*pi*alphaEM)/3;
}

double gd(double alD, double kappa){
    return sqrt(4*pi*alD)/3+kappa*sqrt(4*pi*alphaEM)/3;
}


Proton_Brem_Distribution::Proton_Brem_Distribution(double Beam_E, double epsilon, double mA, double ptmax, double zmax, double zmin, double alphaD,  std::string &mode, double ptmin, std::string position_file){
	Beam_Energy=Beam_E; kappa=epsilon; PTMIN=ptmin; PTMAX=ptmax; ZMAX = zmax; ZMIN = zmin; MA=mA; model=mode; alpha_D = alphaD;
	sppM = pow(2*mp+Mpp,2);
	set_mass(mA);
	calc_V_prod_rate();

	if (!position_file.empty()) {
		use_positions = true;
		std::ifstream instream(position_file);
		if (!instream.is_open()) {
			std::cerr << "Could not open position file: " << position_file << std::endl;
			use_positions = false;
		} else {
			std::string line;
			while (std::getline(instream, line)) {
				if (line.empty() || line[0] == '#') continue;
				std::istringstream iss(line);
				double t, x, y, z;
				if (iss >> t >> x >> y >> z ) {
					position_list.push_back({x, y, z, t});
				}
			}
			std::cout << "Loaded " << position_list.size() << " positions from " << position_file << std::endl;
		}
	} else {
		use_positions = false;
	}
}

//Total proton-proton scattering cross section
double Proton_Brem_Distribution::sigmapp(double s){
	return Hpp*pow(log(s/sppM),2)+Ppp+R1pp*pow(s/sppM,-eta1pp)-R2pp*pow(s/sppM,-eta2pp);
}

//Very basic version of form factor. Maybe should move form factors from DMNscattering.cpp into their own file and include them? Probably do this when I do the big constants reorganization.
/*
double Proton_Brem_Distribution::F_1_proton(double q2){
	return pow(1+q2/mD2,-2);
}
*/

/*
	This is the timelike electromagnetic form factor established in 
	arXiv:0910.5589. 
*/

double mrh = 0.77, mome = 0.77, mrhop = 1.25, mrhopp = 1.45, momep = 1.25, momepp = 1.45, gammarho= 0.15, gammaome = 0.0085, gammarhop=0.3, gammaomep= 0.3, gammarhopp = 0.5, gammaomepp = 0.5;

double f1ra = 0.6165340033101271; double f1rb = 0.22320420111672623; double f1rc = -0.33973820442685326;
double f1wa = 1.0117544786579074; double f1wb = -0.8816565944110686; double f1wc = 0.3699021157531611;

complex<double> F1r(double q2){
 	return f1ra*mrh*mrh/(mrh*mrh-complex<double>(q2,mrh*gammarho))+f1rb*mrhop*mrhop/(mrhop*mrhop-complex<double>(q2,mrhop*gammarhop))\
 	+f1rc*mrhopp*mrhopp/(mrhopp*mrhopp-complex<double>(q2,mrhopp*gammarhopp));
 } 

complex<double> F1w(double q2){
 	return f1wa*mome*mome/(mome*mome-complex<double>(q2,mome*gammaome))+f1wb*momep*momep/(momep*momep-complex<double>(q2,momep*gammaomep))\
 	+f1wc*momepp*momepp/(momepp*momepp-complex<double>(q2,momepp*gammaomepp));
 }

complex<double> F_1_proton(double q2){
	return F1r(q2)+F1w(q2);
}

complex<double> F_1_proton_baryonic(double q2, double kappa, double alD){
	return 0.5*(gu(alD, kappa)-gd(alD, kappa))*F1r(q2) + 1.5*(gu(alD, kappa)+gd(alD, kappa))*F1w(q2);
}

double Proton_Brem_Distribution::d2N_proton_brem_to_V(double z, double pt2){
	if(model=="proton_brem_baryonic"){
		return pow(std::abs(F_1_proton_baryonic(MA*MA,kappa,alpha_D)),2)*sigmapp(2*mp*(Beam_Energy-sqrt(MA*MA+pt2+z*z*(pow(Beam_Energy,2)-mp*mp))))/sigmapp(2*mp*Beam_Energy)*wpp(z,pt2, MA)/4.0/pi;
	}
	else 
		return pow(std::abs(F_1_proton(MA*MA)),2)*sigmapp(2*mp*(Beam_Energy-sqrt(MA*MA+pt2+z*z*(pow(Beam_Energy,2)-mp*mp))))/sigmapp(2*mp*Beam_Energy)*pow(kappa,2)*alphaEM*wpp(z,pt2,MA);
}

void Proton_Brem_Distribution::set_fit_parameters(production_channel &par){
	par.query_dist_param("rD",rD);
	// par.query_dist_param("mD2",mD2);
	par.query_dist_param("H",Hpp);
	par.query_dist_param("M",Mpp);
	par.query_dist_param("eta1",eta1pp);
	par.query_dist_param("eta2",eta2pp);
	par.query_dist_param("R1pp",R1pp);
	par.query_dist_param("R2pp",R2pp);
	par.query_dist_param("Ppp",Ppp);
	sppM = pow(2*mp+Mpp,2);
	calc_V_prod_rate();
	max_prod = d2N_proton_brem_to_V(ZMIN,PTMIN);
}

void Proton_Brem_Distribution::calc_V_prod_rate(){
	std::function<double(double, double)> func = std::bind(&Proton_Brem_Distribution::d2N_proton_brem_to_V,this,_1,_2);
	if(ZMIN>ZMAX){
		vprodrate=0;
	}
	else
		vprodrate = SimpsonCubature(func,ZMIN,ZMAX,100,PTMIN,PTMAX,100);//Will need to tweak this. Hopefully come up with a more general algorithm at some point.

	max_prod=d2N_proton_brem_to_V(ZMIN,PTMIN);
};

void Proton_Brem_Distribution::sample_particle(Particle &part){
	double mom, theta, phi;
	sample_momentum(mom, theta, phi);
	part.ThreeMomentumPolar(mom, theta, phi);
	if (use_positions && !position_list.empty()) {
		int idx = Random::Flat(0, position_list.size() - 1);
		part.Set_Origin(position_list[idx].x, position_list[idx].y, position_list[idx].z);
		part.Set_Creation_Time(position_list[idx].t);
	}
}

void Proton_Brem_Distribution::sample_momentum(double &pmom, double &theta, double &phi){
	double z, pt, hold;
	while(true){
		z = Random::Flat(ZMIN,ZMAX);
		pt = Random::Flat(PTMIN,PTMAX);
		if((hold=d2N_proton_brem_to_V(z,pt))>Random::Flat()*max_prod){
			if(max_prod<hold)
				max_prod=hold;
			break;
		}
	}
	phi = Random::Flat(0,2*pi);
	double pz = sqrt(pow(Beam_Energy,2)-mp*mp)*z;
	theta=atan2(pt,pz);
	pmom = sqrt(pz*pz+pt*pt);
}





/*

Using Quasi-Real Approximation (QRA) formalism
arXiv:2409.09123 (update of arXiv:2108.05900, whose splitting function has an
unphysical 1/mV^2 term from the longitudinal polarization).

z is the momentum fraction carried by the dark photon, H = pt2 + z^2 mp^2 + (1-z) mV^2,
and Delta2 = H/z = mp^2 - p'^2 is how far off shell the intermediate proton is.
Only the Dirac form factor F_1 is included, as in the WW version above.

*/
Proton_Brem_QRA_Distribution::Proton_Brem_QRA_Distribution(double Beam_E, double epsilon, double mA, double ptmax, double zmax, double zmin, double alphaD,  std::string &mode, double ptmin, std::string position_file){
	Beam_Energy=Beam_E; kappa=epsilon; PTMIN=ptmin; PTMAX=ptmax; ZMAX = zmax; ZMIN = zmin; MA=mA; model=mode; alpha_D = alphaD;
	sppM = pow(2*mp+Mpp,2);
	set_mass(mA);
	calc_V_prod_rate();

	if (!position_file.empty()) {
		std::ifstream instream(position_file);
		if (!instream.is_open())
			std::cerr << "Could not open position file: " << position_file << std::endl;
		std::string line;
		while (std::getline(instream, line)) {
			if (line.empty() || line[0] == '#') continue;
			std::istringstream iss(line);
			double t, x, y, z;
			if (iss >> t >> x >> y >> z)
				position_list.push_back({x, y, z, t});
		}
		std::cout << "Loaded " << position_list.size() << " positions from " << position_file << std::endl;
	}
}

double sigma_NSD(double s){
    return 1.76 + 19.8 * pow(s, 0.057);  // s in GeV^2
}

double Delta2(double z, double pt2, double mV){
    return (pt2 + z*z*mp*mp + (1.0 - z)*mV*mV) / z;
}

// w_1^eff of arXiv:2409.09123 is alphaEM*kappa^2/(2 pi) * P_QRA/Delta2
double P_QRA(double z, double pt2, double mV){
    double D2 = Delta2(z, pt2, mV);

    double term1 = (1.0 + (1.0 - z)*(1.0 - z)) / z;
    double term2 = (1.0 - z) * (2.0*mp*mp + mV*mV) / D2;

    return (1.0 / z) * (term1 - term2);
}

// Off-shell form factor K = 1/(1 + (p'^2 - mp^2)^2/Lambda^4). Lambda = 1-2 GeV is the
// uncertainty range used in the papers, and is the largest uncertainty on the rate.
double F_ISR(double Delta2){
    constexpr double Lambda = 1.5; // GeV
    double L4 = pow(Lambda, 4);
    return L4 / (L4 + Delta2*Delta2);
}



double Proton_Brem_QRA_Distribution::d2N_proton_brem_to_V(double z, double pt2){
	
	if(z <= 0.0 || z >= 1.0) return 0.0;
    if(pt2 < 0.0) return 0.0;

    double D2 = Delta2(z, pt2, MA);

    // form factors
    double FD2 = std::norm(F_1_proton(MA*MA));
    double FISR2 = pow(F_ISR(D2), 2);

    // NSD ratio                 
   	double s = 2.0 * mp * Beam_Energy;
    //double sprime = 2* mp* (Beam_Energy-sqrt(MA*MA+pt2+z*z*(pow(Beam_Energy,2)-mp*mp)));
	double sprime = s * (1-z);
	double sigma_ratio = sigma_NSD(sprime) / sigma_NSD(s);

    double pref = (alphaEM * kappa * kappa) / (2.0 * pi);

    double P = P_QRA(z, pt2, MA);

    return sigma_ratio * FD2 * FISR2 * pref * (P / D2);
}



void Proton_Brem_QRA_Distribution::set_fit_parameters(production_channel &par){
	par.query_dist_param("rD",rD);
	// par.query_dist_param("mD2",mD2);
	par.query_dist_param("H",Hpp);
	par.query_dist_param("M",Mpp);
	par.query_dist_param("eta1",eta1pp);
	par.query_dist_param("eta2",eta2pp);
	par.query_dist_param("R1pp",R1pp);
	par.query_dist_param("R2pp",R2pp);
	par.query_dist_param("Ppp",Ppp);
	sppM = pow(2*mp+Mpp,2);
	calc_V_prod_rate();
}

void Proton_Brem_QRA_Distribution::calc_V_prod_rate(){
	std::function<double(double, double)> func = std::bind(&Proton_Brem_QRA_Distribution::d2N_proton_brem_to_V,this,_1,_2);
	if(ZMIN>ZMAX){
		vprodrate=0;
	}
	else
		vprodrate = SimpsonCubature(func,ZMIN,ZMAX,100,PTMIN*PTMIN,PTMAX*PTMAX,100);//Will need to tweak this. Hopefully come up with a more general algorithm at some point.

	// F_ISR suppresses small z, so the maximum is not at ZMIN. Scan for it.
	max_prod=0;
	for(int i=0; i<=200; i++)
		for(int j=0; j<=200; j++)
			max_prod=std::max(max_prod, d2N_proton_brem_to_V(ZMIN+(ZMAX-ZMIN)*i/200.0,
				PTMIN*PTMIN+(PTMAX*PTMAX-PTMIN*PTMIN)*j/200.0));
	max_prod*=1.02;
};

void Proton_Brem_QRA_Distribution::sample_particle(Particle &part){
	double mom, theta, phi;
	sample_momentum(mom, theta, phi);
	part.ThreeMomentumPolar(mom, theta, phi);
	if (!position_list.empty()) {
		int idx = Random::Flat(0, position_list.size() - 1);
		part.Set_Origin(position_list[idx].x, position_list[idx].y, position_list[idx].z);
		part.Set_Creation_Time(position_list[idx].t);
	}
}

void Proton_Brem_QRA_Distribution::sample_momentum(double &pmom, double &theta, double &phi){
	double z, pt2, pt, hold;
	double PT2MIN = PTMIN * PTMIN;
	double PT2MAX = PTMAX * PTMAX;

	while(true){
		z = Random::Flat(ZMIN,ZMAX);
		pt2 = Random::Flat(PT2MIN,PT2MAX); //samples pt^2
		if((hold=d2N_proton_brem_to_V(z,pt2))>Random::Flat()*max_prod){
			if(max_prod<hold)
				max_prod=hold;
			break;
		}
	}
	pt = sqrt(pt2);
	phi = Random::Flat(0,2*pi);
	double pz = sqrt(pow(Beam_Energy,2)-mp*mp)*z;
	theta=atan2(pt,pz);
	pmom = sqrt(pz*pz+pt*pt);
}

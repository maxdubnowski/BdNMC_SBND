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

double mrh = 0.77526, mome = 0.78265, mrhop = 1.25, mrhopp = 1.45, momep = 1.25, momepp = 1.45, gammarho= 0.15, gammaome = 0.00868, gammarhop=0.3, gammaomep= 0.3, gammarhopp = 0.5, gammaomepp = 0.5;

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
	max_prod = d2N_proton_brem_to_V(ZMIN,PTMIN*PTMIN);
}

void Proton_Brem_Distribution::calc_V_prod_rate(){
	std::function<double(double, double)> func = std::bind(&Proton_Brem_Distribution::d2N_proton_brem_to_V,this,_1,_2);
	if(ZMIN>ZMAX){
		vprodrate=0;
	}
	else
		vprodrate = SimpsonCubature(func,ZMIN,ZMAX,100,PTMIN*PTMIN,PTMAX*PTMAX,100);//Will need to tweak this. Hopefully come up with a more general algorithm at some point.

	max_prod=d2N_proton_brem_to_V(ZMIN,PTMIN*PTMIN);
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
		pt = sqrt(Random::Flat(PTMIN*PTMIN,PTMAX*PTMAX));//flat in pt^2, the variable of d2N
		if((hold=d2N_proton_brem_to_V(z,pt*pt))>Random::Flat()*max_prod){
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
and H/z = mp^2 - p'^2 is how far off shell the intermediate proton is.

production_distribution selects the version:

proton_brem_QRA        As in the paper: form factors F_1 and F_2 from its ancillary files, and a
                       dark photon without width. At the omega it stands for about 8 omegas per
                       proton, which is more than the beam energy allows.
proton_brem_QRA_omega  F_1 only, from the same fit as the WW version above, with the omega pole
                       limited to the omegas measured in pp collisions, at every momentum of the
                       dark photon. The BdNMC paper (arXiv:1609.01770) already calls the peak of
                       this fit an overestimate. meson_per_pi0 of the channel is the number of
                       omegas per pi0. Lambda is 1 GeV, because 1.5 GeV gives too many forward
                       rho0. Do not run it together with omega_decay or rho_decay.

*/
Proton_Brem_QRA_Distribution::Proton_Brem_QRA_Distribution(double Beam_E, double epsilon, double mA, double mX, double omega_per_POT, double ptmax, double zmax, double zmin, double alphaD,  std::string &mode, double ptmin, std::string position_file){
	Beam_Energy=Beam_E; kappa=epsilon; PTMIN=ptmin; PTMAX=ptmax; ZMAX = zmax; ZMIN = zmin; MA=mA; MX=mX; N_omega=omega_per_POT; model=mode; alpha_D = alphaD;
	Lambda = model=="proton_brem_QRA_omega" ? 1.0 : 1.5;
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

// Splitting functions w_1, w_2 and w_12 of arXiv:2409.09123 per kappa^2. They multiply |F_1|^2, |F_2|^2 and Re(F_1 F_2*).
double w1_QRA(double z, double H, double mV){
    return alphaEM/(2*pi*H)*((1+pow(1-z,2))/z - z*(1-z)*(2*mp*mp+mV*mV)/H);
}

double w2_QRA(double z, double H, double mV){
    return w1_QRA(z,H,mV) + alphaEM/(4*pi*mp*mp)*(1-(1-z)*(4*mp*mp+mV*mV)/H)*(1/z - z*(4*mp*mp-mV*mV)/(4*H));
}

double w12_QRA(double z, double H, double mV){
    return alphaEM/(2*pi*H)*(2*z - 3*z*(1-z)*mV*mV/H);
}

// Off-shell form factor K = 1/(1 + (p'^2 - mp^2)^2/Lambda^4). Lambda = 1-2 GeV is the
// uncertainty range used in the papers, and is the largest uncertainty on the rate.
double F_ISR(double Delta2, double Lambda){
    double L4 = pow(Lambda, 4);
    return L4 / (L4 + Delta2*Delta2);
}

// The table step is as wide as the omega and phi peaks, so their poles are taken out before interpolating.
complex<double> omega_phi_poles(double q2){
    return (mome*mome-complex<double>(q2,mome*gammaome))*(mphi*mphi-complex<double>(q2,mphi*0.004249));
}

// Form factors of arXiv:2409.09123, tabulated up to mV = 2 GeV
void F_proton_UA(double mV, complex<double> &F1, complex<double> &F2){
    F1=0; F2=0;
    std::ifstream instream("data/proton_form_factor_UA.dat");
    if(!instream.is_open()){
        std::cerr << "Cannot open data/proton_form_factor_UA.dat" << std::endl;
        throw -1;
    }
    std::string line;
    double m, re1, im1, re2, im2, mlast=0;
    complex<double> G1, G2, G1last, G2last;
    while(std::getline(instream, line)){
        std::istringstream iss(line);
        if(line[0]=='#' || !(iss >> m >> re1 >> im1 >> re2 >> im2)) continue;
        G1 = complex<double>(re1,im1)*omega_phi_poles(m*m);
        G2 = complex<double>(re2,im2)*omega_phi_poles(m*m);
        if(mlast<mV && mV<=m){
            F1 = (G1last+(G1-G1last)*(mV-mlast)/(m-mlast))/omega_phi_poles(mV*mV);
            F2 = (G2last+(G2-G2last)*(mV-mlast)/(m-mlast))/omega_phi_poles(mV*mV);
            return;
        }
        mlast=m; G1last=G1; G2last=G2;
    }
}

// Omega and rho0 mesons measured in pp collisions at 12 to 400 GeV/c have about the same spectrum,
// dN/(dy dpt2) ~ (1-x)^3*exp(-2.6*pt2), with x the energy in the center of mass frame over its maximum
// (Blobel et al., Phys. Lett. B 48 (1974) 73 and NA27, Z. Phys. C 50 (1991) 405). This is dN/(dz dpt2).
double omega_spectrum(double z, double pt2, double Beam_E){
	double P = sqrt(Beam_E*Beam_E-mp*mp);
	double E = sqrt(z*z*P*P+pt2+mome*mome);
	double x = 2*((Beam_E+mp)*E-z*P*P)/(2*mp*(Beam_E+mp)+mome*mome-4*mp*mp);
	return x<1 ? pow(1-x,3)*exp(-2.6*pt2)/E : 0;
}

void Proton_Brem_QRA_Distribution::set_form_factors(){
	F22=0; F12=0;
	if(model=="proton_brem_QRA_baryonic"){
		F11 = std::norm(F_1_proton_baryonic(MA*MA,kappa,alpha_D))/(4*pi*alphaEM*kappa*kappa);
	}
	else if(model=="proton_brem_QRA_omega"){
		// Split the omega term of F_1 into a constant, which keeps F_1(0)=1, and the pole. The width of V adds to that of the omega.
		F1_rest = F_1_proton(MA*MA)-f1wa*mome*mome/(mome*mome-complex<double>(MA*MA,mome*gammaome))+f1wa;
		F1_omega = f1wa*MA*MA/(mome*mome-complex<double>(MA*MA,mome*gammaome+MA*GammaV(MA,MX,kappa,alpha_D)));
		std::function<double(double, double)> func = std::bind(omega_spectrum,_1,_2,Beam_Energy);
		omega_norm = N_omega/SimpsonCubature(func,0,1,200,0,3,200);
	}
	else{
		complex<double> F1, F2;
		F_proton_UA(MA,F1,F2);
		F11 = std::norm(F1); F22 = std::norm(F2); F12 = std::real(F1*std::conj(F2));
	}
}

// |F_1|^2 with the omega pole limited to the measured omegas
double Proton_Brem_QRA_Distribution::F11_omega(double z, double pt2){
	// On its peak an omega turns into V with probability 3*kappa^2/alphaEM*BR(omega->e e)*mome/gammaome,
	// which gives the number of omegas that the full pole stands for.
	double full = pow(f1wa,2)*alphaEM*mome/(3*Br_omega_to_e_e*gammaome)*d2N_QRA(z,pt2,mome,1,0,0);
	double r2 = std::min(1.0,omega_norm*omega_spectrum(z,pt2,Beam_Energy)/full);
	double f11 = std::norm(F1_rest+sqrt(r2)*F1_omega);
	// omega on its mass shell that decays through V*
	if(mome>2*MX)
		f11 += r2*std::norm(F1_omega)*MA*GammaV(MA,MX,kappa,alpha_D)/(mome*gammaome);
	return f11;
}

double Proton_Brem_QRA_Distribution::d2N_QRA(double z, double pt2, double mV, double f11, double f22, double f12){
	if(z <= 0.0 || z >= 1.0) return 0.0;
	double H = pt2 + z*z*mp*mp + (1.0-z)*mV*mV;
	double s = 2.0 * mp * Beam_Energy;
	return sigma_NSD(s*(1-z))/sigma_NSD(s)*pow(F_ISR(H/z,Lambda),2)\
		*(f11*w1_QRA(z,H,mV)+f22*w2_QRA(z,H,mV)+f12*w12_QRA(z,H,mV));
}

double Proton_Brem_QRA_Distribution::d2N_proton_brem_to_V(double z, double pt2){
	if(model=="proton_brem_QRA_omega")
		F11 = F11_omega(z,pt2);
	return pow(kappa,2)*d2N_QRA(z,pt2,MA,F11,F22,F12);
}

void Proton_Brem_QRA_Distribution::set_fit_parameters(production_channel &par){
	par.query_dist_param("Lambda",Lambda);
	calc_V_prod_rate();
}

void Proton_Brem_QRA_Distribution::calc_V_prod_rate(){
	set_form_factors();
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

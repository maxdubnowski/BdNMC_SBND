#ifndef GUARD_Proton_Brem_Dist_h
#define GUARD_Proton_Brem_Dist_h

#include "Parameter.h"
#include "Distribution.h"
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <complex>

struct PosPart {
    double x, y, z, t;
};

class Proton_Brem_Distribution : public Distribution{
		
	public:
		Proton_Brem_Distribution(double Beam_E, double epsilon, double mA, double ptmax, double zmax, double zmin, double alphaD, std::string &mode, double ptmin=0, std::string position_file="");
		double V_prod_rate(){return vprodrate;}
		double d2N_proton_brem_to_V(double z, double pt2);
		void sample_particle(Particle &);
		void sample_momentum(double &, double &, double &);
		void set_fit_parameters(production_channel &); 
	private:
		void calc_V_prod_rate();
		double sigmapp(double s);
		std::string model;//proton_brem_baryonic triggers leptophobic behavior
		// double F_1_proton(double q2);
			
		double Beam_Energy, kappa, alpha_D, PTMIN, PTMAX, ZMAX, ZMIN, MA;
		double vprodrate, max_prod;
			
		//Proton Form Factor parameters
		double rD = 0.8/0.197; 
		//double mD2 = 12.0/rD/rD;
		//Proton Cross Section fit parameters
		double Hpp = 0.2704; 
		double Mpp=2.2127; 
		double sppM; 
		double eta1pp=0.451; 
		double eta2pp=0.549; 
		double R1pp=12.98; 
		double R2pp=7.38; 
		double Ppp = 34.49;

		std::vector<PosPart> position_list;
		bool use_positions;
};



class Proton_Brem_QRA_Distribution : public Distribution{

	public:
		Proton_Brem_QRA_Distribution(double Beam_E, double epsilon, double mA, double mX, double omega_per_POT, double ptmax, double zmax, double zmin, double alphaD, std::string &mode, double ptmin=0, std::string position_file="");
		double V_prod_rate(){return vprodrate;}
		double d2N_proton_brem_to_V(double z, double pt2);
		void sample_particle(Particle &);
		void sample_momentum(double &, double &, double &);
		void set_fit_parameters(production_channel &); 
	private:
		void calc_V_prod_rate();
		void set_form_factors();
		double d2N_QRA(double z, double pt2, double mV, double f11, double f22, double f12);
		double F11_omega(double z, double pt2);
		std::string model;//proton_brem_QRA, proton_brem_QRA_omega, or proton_brem_QRA_baryonic for leptophobic behavior
			
		double Beam_Energy, kappa, alpha_D, PTMIN, PTMAX, ZMAX, ZMIN, MA, MX, N_omega;
		double vprodrate, max_prod;
		double Lambda;//GeV, scale of the off-shell form factor
		double F11, F22, F12;//|F_1|^2, |F_2|^2 and Re(F_1 F_2*) at mA
		std::complex<double> F1_rest, F1_omega;//only for proton_brem_QRA_omega
		double omega_norm;

		std::vector<PosPart> position_list;

};

#endif

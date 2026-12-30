#include "branchingratios.h"
#include "Integrator.h"
#include "Random.h"
#include "Kinematics.h"
#include "constants.h"
#include <functional>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <complex>

#include <fstream>
#include <vector>
#include <memory>

using std::cout; using std::endl;

const double mp = MASS_PROTON;
//const double mpim = MASS_PION_CHARGED;
//const double metap = 0.95778;
const double Br_etap_to_gamma_gamma=0.02307;
const double Br_phi_to_e_e=2.979e-4;
const double Br_rho_to_e_e = 4.72e-5;
const double brpi0to2gamma = 0.98823;
const double Br_omega_to_pi0_gamma = 0.0835;
const double bretato2gamma = 0.3936;
const double mmuon = MASS_MUON;
const double etafactor = 0.61;
const double Gamma_rho   = 0.1474;
const double Gamma_omega= 0.00868;
const double Gamma_phi  = 0.004249;


const std::string rratio_filename = "data/rratio.dat";
static std::shared_ptr<Linear_Interpolation> rratio;
bool rratio_loaded=false;

/********************
 * R-RATIO
 ********************/
//Should just write a general function for reading in data files.
void Load_2D_Interpolation(const std::string& filename, std::shared_ptr<Linear_Interpolation>& ff){
    std::ifstream instream(filename);
    if(!instream.is_open()){
        std::cerr << "Cannot open " << filename << std::endl;
        throw -1;
    }
    std::vector<double> dist;
    double in, x_min, x_max;
    instream >> x_min;
    instream >> in;
    dist.push_back(in);
    while(instream >> x_max){
        instream >> in;
        dist.push_back(in);
    }

    ff = std::shared_ptr<Linear_Interpolation>(new Linear_Interpolation(dist, x_min,x_max));
}


/********************
 *KINETIC COUPLING
 ********************/


double brpi0toVgamma(double mv, double mx, double kappa, double alphaD){
    if(mv>mpi0)
        return 0;
    return 2*pow(kappa,2)*pow(1-mv*mv/pow(mpi0,2),3)*brpi0to2gamma;
}

//Transition form factor of the eta, single pole; NA60 (1608.07898): Lambda^-2 = 1.934 +- 0.084 GeV^-2
double F2_eta(double s){
    return pow(1.0-1.934*s,-2);
}

double bretatoVgamma(double mv, double mx, double kappa, double alphaD){
    if(mv>meta)
        return 0;
    return 2*pow(kappa,2)*pow(1-mv*mv/pow(meta,2),3)*bretato2gamma*F2_eta(mv*mv);
}

double rhofunc(double x){
    if(x<0.77)
        return exp(-14*(0.77-x));
    else
        return exp(20*(0.77-x));
}

//Vector meson (mass m, width Gamma) turning into V through kinetic mixing. V can be on its mass shell or the
//meson can be, so the two widths add. Multiply by brV_to_dm_dm for dark matter.
double brvector_to_V(double m, double Gamma, double br_ee, double mv, double mx, double kappa, double alphaD){
    double width = m*Gamma+mv*GammaV(mv,mx,kappa,alphaD);
    return 3.0*pow(kappa,2)/alphaEM*br_ee*m*m*width/(pow(m*m-mv*mv,2)+width*width);
}

double brrho_to_V(double mv, double mx, double kappa, double alphaD){
    if(mv>1.6)
        return 0.0;
    return brvector_to_V(mrho,Gamma_rho,Br_rho_to_e_e,mrho,mx,kappa,alphaD)*rhofunc(mv);
}

double bromega_to_V(double mv, double mx, double kappa, double alphaD){
    if(mv-momega>0.1||momega-mv>0.1)
        return 0.0;
    return brvector_to_V(momega,Gamma_omega,Br_omega_to_e_e,mv,mx,kappa,alphaD);
}

std::complex<double> F_etap(double s);

//I could give this the off-shell treatment, but probably not worth it.
double br_eta_prime_to_V(double mv, double mx, double kappa, double alphaD){ //This is purely an onshell calculation, not off-shell. We calculate the off-shell Dalitz decay later
    if(mv>=metap)
        return 0;
    return 2*pow(kappa,2)*pow(1-pow(mv/metap,2),3)*Br_etap_to_gamma_gamma*std::norm(F_etap(mv*mv));
}

double brphi_to_V(double mv, double mx, double kappa, double alphaD){
    if(mv-mphi>0.15||mphi-mv>0.15)
        return 0.0;
    return brvector_to_V(mphi,Gamma_phi,Br_phi_to_e_e,mv,mx,kappa,alphaD);
}

double brmasstoVgamma(double mass, double mv, double mx, double kappa, double alphaD){
    if(mv>mass)
        return 0;
    return 2*pow(kappa,2)*pow(1-mv*mv/pow(mass,2),3);//scaling less dubious
}

//V to l+l-
double Gamma_V_to_leptons(double mA, double eps, double ml){
    if(mA<2*ml){
        return 0;
    }
    return  pow(eps*G_ELEC,2)*sqrt(pow(mA,2)-4*ml*ml)*(mA*mA+2*ml*ml)/(12*pi*mA*mA);
}

double Gamma_V_to_hadrons(double mv, double kappa){
    if(!rratio_loaded){
        Load_2D_Interpolation(rratio_filename,rratio);
        rratio_loaded=true;
    }
    if(mv>MASS_MUON)
        return Gamma_V_to_leptons(mv,kappa,MASS_MUON)*rratio->Interpolate(mv*mv);   
    return 0;
}

double Gamma_V_to_visible(double mv, double kappa){
    return Gamma_V_to_leptons(mv, kappa, MASS_ELECTRON)+Gamma_V_to_leptons(mv, kappa, MASS_MUON)+Gamma_V_to_hadrons(mv, kappa);
}

double Gamma_V(double mv, double mx, double kappa, double alphaD){
    return Gamma_V_to_visible(mv, kappa)+GammaV_to_dm_dm(mv, mx, kappa, alphaD);
}

double GammaV(double mv, double mx, double kappa, double alphaD){
    double term = 0;
    if(mv>2*mx){
        term = alphaD*(mv*mv-4*mx*mx)*sqrt(mv*mv/4-mx*mx);
    }
    if(mv>2*MASS_ELECTRON){
        term += 4*pow(kappa,2)*alphaEM*(2*pow(MASS_ELECTRON,2)+mv*mv)*sqrt(mv*mv/4-pow(MASS_ELECTRON,2));
    }
    if(mv>2*mmuon){
        term += 4*pow(kappa,2)*alphaEM*(2*pow(mmuon,2)+mv*mv)*sqrt(mv*mv/4-pow(mmuon,2));//I need to multiply this by the RRatio, but it's a minor overall effect when V->DM+DM is available;
    }
    return 1.0/(6.0*mv*mv)*(term);
}

double GammaV_to_dm_dm(double mv, double mx, double kappa, double alphaD){
    if(mv<=2*mx)
        return 0;
    return alphaD*(mv*mv-4*mx*mx)*sqrt(mv*mv/4.0-mx*mx)/(6.0*mv*mv);
}

double brV_to_dm_dm(double mv, double mx, double kappa, double alphaD){
    if(mv<=2*mx)
        return 0;
    return GammaV_to_dm_dm(mv, mx, kappa, alphaD)/GammaV(mv, mx, kappa, alphaD);
}

double d2brpi0_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD, double s, double theta){
    return brpi0to2gamma*sqrt(1-4*mx*mx/s)*pow(pow(mpi0,2)-s,3)*(s-4*mx*mx)*alphaD*pow(kappa,2)*pow(sin(theta),3)/(8*pow(mpi0,6)*pi*(pow(s-mv*mv,2)+pow(mv*GammaV(mv,mx,kappa,alphaD),2)));
}

double dbrpi0_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD, double s){
    return brpi0to2gamma*sqrt(1.0-4.0*mx*mx/s)*pow(pow(mpi0,2)-s,3)*(s-4.0*mx*mx)*alphaD*pow(kappa,2)/(6.0*pow(mpi0,6)*pi*(pow(s-mv*mv,2)+pow(mv*GammaV(mv,mx,kappa,alphaD),2)));
}

double brpi0_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD){
    using namespace std::placeholders;
    auto dbr = std::bind(dbrpi0_to_gamma_dm_dm,mv,mx,kappa,alphaD,_1);
    return DoubleExponential_adapt(dbr,4*mx*mx,pow(mpi0,2),100,0.1,1e-4);
}

double d2breta_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD, double s, double theta){
    return F2_eta(s)*bretato2gamma*sqrt(1-4*mx*mx/s)*pow(pow(meta,2)-s,3)*(s-4*mx*mx)*alphaD*pow(kappa,2)*pow(sin(theta),3)/(8*pow(meta,6)*pi*(pow(s-mv*mv,2)+pow(mv*GammaV(mv,mx,kappa,alphaD),2)));
}

double dbreta_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD, double s){
    return F2_eta(s)*bretato2gamma*sqrt(1.0-4.0*mx*mx/s)*pow(pow(meta,2)-s,3)*(s-4.0*mx*mx)*alphaD*pow(kappa,2)/(6.0*pow(meta,6)*pi*(pow(s-mv*mv,2)+pow(mv*GammaV(mv,mx,kappa,alphaD),2)));
}

double breta_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD){
    using namespace std::placeholders;
    auto dbr = std::bind(dbreta_to_gamma_dm_dm,mv,mx,kappa,alphaD,_1);
	return DoubleExponential_adapt(dbr,4*mx*mx,pow(meta,2),100,0.1,1e-4);
}




/*
Using VMD for the eta' channel

*/

//Because Rho width is so wide, its decay width is energy dependent
double q(double s){
    return 0.5*sqrt(s-4*MASS_PION_CHARGED*MASS_PION_CHARGED);
}

double Gamma_rho_s (double s){
    if (s > 4*MASS_PION_CHARGED*MASS_PION_CHARGED){
        return Gamma_rho * (mrho / sqrt(s)) *pow( (q(s) / q(mrho*mrho)),3);
    }
    else{
        return 0;
    }
}


std::complex<double> F_etap(double s){
    using cd = std::complex<double>;
    cd I(0.0,1.0); // a + bi = (a,b)
    //from the measured widths of eta'->V gamma, phi->eta' gamma and V->ee (PDG 2025)
    double c_rho = 0.771;
    double c_omega = 0.072;
    double c_phi = 0.157;

    cd F = 0.0;

    // rho
    F += c_rho * mrho*mrho / (mrho*mrho - s - I*mrho*Gamma_rho_s(s));

    // omega
    F += c_omega * momega*momega / (momega*momega - s - I*momega*Gamma_omega);

    // phi 
    F += c_phi * mphi*mphi / (mphi*mphi - s - I*mphi*Gamma_phi);

    return F;
}

double d2bretap_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD, double s, double theta){

    if(s < 4*mx*mx) return 0.0;

    double beta = sqrt(1.0 - 4.0*mx*mx/s);
    double propV = pow(s - mv*mv, 2)+ pow(mv*GammaV(mv, mx, kappa, alphaD), 2);
    double pref = pow(kappa,2) * alphaD /(8.0 * pi * pow(metap,6));

    std::complex<double> F = F_etap(s);
    double FF2 = std::norm(F);

    return pref * beta * (s - 4.0*mx*mx) * pow(sin(theta),3) * pow(metap*metap - s, 3) * FF2  * Br_etap_to_gamma_gamma / propV;
}


//Integrate over theta: multiplies by 4/3
double dbretap_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD, double s){

    if(s < 4*mx*mx) return 0.0; //DM particles are on shell

    double beta = sqrt(1.0 - 4.0*mx*mx/s);
    double propV = pow(s - mv*mv, 2) + pow(mv*GammaV(mv, mx, kappa, alphaD), 2);
    double pref = pow(kappa,2) * alphaD / (6.0 * pi * pow(metap,6));

    std::complex<double> F = F_etap(s);
    double FF2 = std::norm(F);

    return pref * beta * (s - 4.0*mx*mx) * pow(metap*metap - s, 3) * FF2  * Br_etap_to_gamma_gamma / propV;
}


double bretap_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD){
    using namespace std::placeholders;
    auto dbr = std::bind(dbretap_to_gamma_dm_dm,mv,mx,kappa,alphaD,_1);
	return DoubleExponential_adapt(dbr,4*mx*mx,pow(metap,2),100,0.1,1e-4);
}


/* incorrect treatment for eta prime channel
double d2bretap_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD, double s, double theta){
    double beta = sqrt(1.0-4.0*mx*mx/s);
    double prop = (pow(s-mv*mv, 2)+ pow(mv*GammaV(mv, mx, kappa, alphaD),2));
    double common = beta * (s - 4.0 * mx*mx) * alphaD * pow(kappa,2) * pow(sin(theta), 3) / (8.0 * pow(metap, 6) * pi * prop);
    double tot =0;
    //etap -> gamma gamma
    if (s < metap*metap){
        tot += 2.0 * Br_etap_to_gamma_gamma*pow(metap*metap - s, 3);
    }

    //etap -> gamma rho
    if(s < pow(metap - mrho, 2)){
        tot += Br_etap_to_gamma_rho * pow(pow(metap - mrho, 2) - s, 3);
    }

    //etap -> gamma omega
    if(s < pow(metap - momega, 2)){
        tot += Br_etap_to_gamma_omega * pow(pow(metap - momega, 2) - s, 3);
    }

    return common * tot;
}

double dbretap_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD, double s){
    double beta = sqrt(1.0-4.0*mx*mx/s);
    double prop = (pow(s-mv*mv, 2)+ pow(mv*GammaV(mv, mx, kappa, alphaD),2));
    double common = beta * (s - 4.0 * mx*mx) * alphaD * pow(kappa,2) / (6.0 * pow(metap, 6) * pi * prop);
    double tot =0;
    //etap -> gamma gamma
    if (s < metap*metap){
        tot += 2.0 * Br_etap_to_gamma_gamma*pow(metap*metap - s, 3);
    }

    //etap -> gamma rho
    if(s < pow(metap - mrho, 2)){
        tot += Br_etap_to_gamma_rho * pow(pow(metap - mrho, 2) - s, 3);
    }

    //etap -> gamma omega
    if(s < pow(metap - momega, 2)){
        tot += Br_etap_to_gamma_omega * pow(pow(metap - momega, 2) - s, 3);
    }

    return common * tot;
}

double bretap_to_gamma_dm_dm(double mv, double mx, double kappa, double alphaD){
    using namespace std::placeholders;
    auto dbr = std::bind(dbretap_to_gamma_dm_dm,mv,mx,kappa,alphaD,_1);
	return DoubleExponential_adapt(dbr,4*mx*mx,pow(metap,2),100,0.1,1e-4);
}
*/


/*
omega -> pi0 V, from the measured omega -> pi0 gamma. The momentum enters to the third power, and the
form factor is that of NA60 (1608.07898), Lambda^-2 = 2.223 +- 0.026 GeV^-2.
*/
double bromegatoVpi0(double mv, double mx, double kappa, double alphaD){
    if(mv>=momega-mpi0)
        return 0;
    return pow(kappa,2)*Br_omega_to_pi0_gamma*pow(TriangleFunc(momega,mpi0,mv)/TriangleFunc(momega,mpi0,0),3)*pow(1.0-2.223*mv*mv,-2);
}

double d2bromega_to_pi0_dm_dm(double mv, double mx, double kappa, double alphaD, double s, double theta){
    return bromegatoVpi0(sqrt(s),mx,kappa,alphaD)*sqrt(1-4*mx*mx/s)*(s-4*mx*mx)*alphaD*pow(sin(theta),3)/(16*pi*(pow(s-mv*mv,2)+pow(mv*GammaV(mv,mx,kappa,alphaD),2)));
}

double dbromega_to_pi0_dm_dm(double mv, double mx, double kappa, double alphaD, double s){
    return bromegatoVpi0(sqrt(s),mx,kappa,alphaD)*sqrt(1-4*mx*mx/s)*(s-4*mx*mx)*alphaD/(12*pi*(pow(s-mv*mv,2)+pow(mv*GammaV(mv,mx,kappa,alphaD),2)));
}

double bromega_to_pi0_dm_dm(double mv, double mx, double kappa, double alphaD){
    using namespace std::placeholders;
    auto dbr = std::bind(dbromega_to_pi0_dm_dm,mv,mx,kappa,alphaD,_1);
	return DoubleExponential_adapt(dbr,4*mx*mx,pow(momega-mpi0,2),100,0.1,1e-4);
}


//This is a nebulous placeholder function. I don't know how well it will work!
double brmasstoV(double mass, double mv, double mx, double kappa, double alphaD){
    if(mv>mass){
        return 0;
    }
    return pow(kappa,2)*pow(1-mv*mv/pow(mass,2),3)*0.5;
}

double d2brmass_to_dm_dm(double mmeson, double mv, double mx, double kappa, double alphaD, double s, double theta){
//   return alphaD*pow(kappa,2)*sqrt(1-4*mx*mx/s)*(1-s/pow(mpi0,2))*(pow(pow(mpi0,2)-s,2)-16*pow(TriangleFunction(mpi0,s,0)*TriangleFunction(s,mx,mx)*cos(theta),2)*s)*Sin(theta)/(8*mpi0^4*pi*(pow(s-mv*mv,2)+pow(mv*GammaV(mv,mx,kappa,alphaD),2)))
    return sqrt(1-4*mx*mx/s)*pow(pow(mmeson,2)-s,3)*(s-4*mx*mx)*alphaD*pow(kappa,2)*pow(sin(theta),3)/(8*pow(mmeson,6)*pi*(pow(s-mv*mv,2)+pow(mv*GammaV(mv,mx,kappa,alphaD),2)));
}

double dbrmass_to_dm_dm(double mmeson, double mv, double mx, double kappa, double alphaD, double s){
    return sqrt(1.0-4.0*mx*mx/s)*pow(pow(mmeson,2)-s,3)*(s-4.0*mx*mx)*alphaD*pow(kappa,2)/(6.0*pow(mmeson,6)*pi*(pow(s-mv*mv,2)+pow(mv*GammaV(mv,mx,kappa,alphaD),2)));
}

double brmass_to_dm_dm(double mmeson, double mv, double mx, double kappa, double alphaD){
    using namespace std::placeholders;
    auto dbr = std::bind(dbrmass_to_dm_dm,mmeson, mv,mx,kappa,alphaD,_1);
    return DoubleExponential_adapt(dbr,4*mx*mx,pow(mmeson,2),100,0.1,1e-4);
}

//dN/dz/dpt2 per alpha*kappa^2
double wpp(double z, double pt2, double mA){
	double H = pt2+(1-z)*mA*mA + pow(z*mp,2);
	return 1.0/(2*pi*H)*((1+pow(1-z,2))/z-2*z*(1-z)*((2*mp*mp+mA*mA)/H-2*pow(z*mp*mp/H,2))+2*z*(1-z)*(1+pow(1-z,2))*pow(mp*mA/H,2)+2*z*pow((1-z)*mA*mA/H,2));
}

double wpp_scalar(double z, double pt2, double mA, double epsilon){
	double H = pt2+(1-z)*mA*mA + pow(z*mp,2);
	return pow(epsilon,2)*alphaEM/(8*pi)*(8*pow(mp,4)*(z-1)*pow(z,3)/pow(H,3)+4*pow(mp*mA,2)*(z-1)*pow(z,3)/pow(H,3)-8*pow(mp,2)*(z-1)*z/pow(H,2)+z/H);
}

/********************
 *BARYONIC COUPLING
 ********************/


//Not implemented for masses above the three pion threshold.

double GammaVB_to_dm_dm(double mv, double mx, double kappa, double alphaD){
    if(mv>2*mx){
         return alphaD*(mv*mv-4*mx*mx)*sqrt(mv*mv/4-mx*mx)/(6*mv*mv);
    }
    return 0; 
}

double GammaVB(double mv, double mx, double kappa, double alphaD){
    return GammaVB_to_dm_dm(mv, mx, kappa, alphaD);
}

double brVB_to_dm_dm(double mv, double mx, double kappa, double alphaD){
    if(mv<=2*mx)
        return 0;
    return GammaVB_to_dm_dm(mv, mx, kappa, alphaD)/GammaVB(mv, mx, kappa, alphaD);
}

double brpi0toVBgamma(double mv, double mx, double kappa, double alphaD){
    if(mv>mpi0)
        return 0;
    return 2*pow(sqrt(alphaD/alphaEM)-kappa,2)*pow(1-mv*mv/pow(mpi0,2),3)*brpi0to2gamma;
}

double d2brpi0_to_gamma_dm_dm_baryonic(double mv, double mx, double kappa, double alphaD, double s, double theta){
    return brpi0to2gamma*sqrt(1-4*mx*mx/s)*pow(pow(mpi0,2)-s,3)*(s-4*mx*mx)*pow(alphaD,1)*pow(sqrt(alphaD/alphaEM)-kappa,2)*pow(sin(theta),3)/(8*pow(mpi0,6)*pi*(pow(s-mv*mv,2)+pow(mv*GammaVB(mv,mx,kappa,alphaD),2)));
}

double dbrpi0_to_gamma_dm_dm_baryonic(double mv, double mx, double kappa, double alphaD, double s){
    return brpi0to2gamma*sqrt(1.0-4.0*mx*mx/s)*pow(pow(mpi0,2)-s,3)*(s-4.0*mx*mx)*pow(alphaD,1)*pow(sqrt(alphaD/alphaEM)-kappa,2)/(6.0*pow(mpi0,6)*pi*(pow(s-mv*mv,2)+pow(mv*GammaVB(mv,mx,kappa,alphaD),2)));
}

double brpi0_to_gamma_dm_dm_baryonic(double mv, double mx, double kappa, double alphaD){
    using namespace std::placeholders;
    auto dbr = std::bind(dbrpi0_to_gamma_dm_dm_baryonic,mv,mx,kappa,alphaD,_1);
    if(mv>2*mx&&mv<mpi0){
        double up = mv*mv+5*mv*GammaVB(mv, mx, kappa, alphaD);
        double down = mv*mv-5*mv*GammaVB(mv, mx, kappa, alphaD);
        if(down<4*mx*mx)
            down = 4*mx*mx;

        if(up>pow(mpi0,2))
            up = pow(mpi0,2);

        double low = DoubleExponential_adapt(dbr,4*mx*mx,down, 2 ,0.1,1e-4);
        double mid = DoubleExponential_adapt(dbr,down, up, 2 ,0.1,1e-5);
        double high = DoubleExponential_adapt(dbr, up, pow(mpi0,2), 2 ,0.1,1e-4);
        return low+mid+high;
    }
    else{
        return DoubleExponential_adapt(dbr,4*mx*mx,pow(mpi0,2),100,0.1,1e-4);
    }
}

double bretatoVBgamma(double mv, double mx, double kappa, double alphaD){
    if(mv>meta)
        return 0;
    return 2*pow(etafactor*sqrt(alphaD/alphaEM)-kappa,2)*pow(1-mv*mv/pow(meta,2),3)*bretato2gamma;
}

double d2breta_to_gamma_dm_dm_baryonic(double mv, double mx, double kappa, double alphaD, double s, double theta){
    return bretato2gamma*sqrt(1-4*mx*mx/s)*pow(pow(meta,2)-s,3)*(s-4*mx*mx)*pow(alphaD,1)*pow(etafactor*sqrt(alphaD/alphaEM)-kappa,2)*pow(sin(theta),3)/(8*pow(meta,6)*pi*(pow(s-mv*mv,2)+pow(mv*GammaVB(mv,mx,kappa,alphaD),2)));
}

double dbreta_to_gamma_dm_dm_baryonic(double mv, double mx, double kappa, double alphaD, double s){
    return bretato2gamma*sqrt(1.0-4.0*mx*mx/s)*pow(pow(meta,2)-s,3)*(s-4.0*mx*mx)*pow(alphaD,1)*pow(etafactor*sqrt(alphaD/alphaEM)-kappa,2)/(6.0*pow(meta,6)*pi*(pow(s-mv*mv,2)+pow(mv*GammaVB(mv,mx,kappa,alphaD),2)));
}

double breta_to_gamma_dm_dm_baryonic(double mv, double mx, double kappa, double alphaD){
    using namespace std::placeholders;
    auto dbr = std::bind(dbreta_to_gamma_dm_dm_baryonic,mv,mx,kappa,alphaD,_1);
    if(mv>2*mx&&mv<meta){
        double up = mv*mv+5*mv*GammaVB(mv, mx, kappa, alphaD);
        double down = mv*mv-5*mv*GammaVB(mv, mx, kappa, alphaD);
        if(down<4*mx*mx)
            down = 4*mx*mx;

        if(up>pow(meta,2))
            up = pow(meta,2);
        
        double low = DoubleExponential_adapt(dbr,4*mx*mx,down, 100 ,0.1,1e-4);
        double mid = DoubleExponential_adapt(dbr,down, up, 100 ,0.1,1e-4);
        double high = DoubleExponential_adapt(dbr, up, pow(meta,2), 100 ,0.1,1e-4);
        return low+mid+high;
    }
    else{
        return DoubleExponential_adapt(dbr,4*mx*mx,pow(meta,2),100,0.1,1e-4);
    }
}

double bromega_to_Vb(double mv, double mx, double kappa, double alphaD){

    return 0.25*pow(2*sqrt(alphaD/alphaEM)-kappa,2)*alphaD/alphaEM*Br_omega_to_e_e*pow(momega,4)/ \
        (pow(pow(momega,2)-pow(mv,2),2)+1e-4*pow(momega,4))*pow(1-4*pow(mx/mv,2),1.5);//Where does that 1e-4 come from? Must be the width of Omega.
}

double brphi_to_Vb(double mv, double mx, double kappa, double alphaD){
	if(mv-mphi>0.25||mphi-mv>0.25)
        return 0.0;
    return 0.25*pow(-sqrt(alphaD/alphaEM)-kappa,2)*alphaD/alphaEM*Br_phi_to_e_e*pow(momega,4)/ \
        (pow(pow(mphi,2)-pow(mv,2),2)+1e-4*pow(mphi,4))*pow(1-4*pow(mx/mv,2),1.5);
}

/*
 * DARK AXION WITH DARK PHOTON
 */
//This is currently incomplete, there are a bunch of processes I have
//yet to consider. Maybe I should go to Madgraph instead of doing it by hand?
namespace Ax_DP{

    //From https://arxiv.org/abs/1611.01466
    double Gamma_dp_to_a_gamma(double mA, double ma, double Gaggp){
        if(ma>=mA){
            return 0;
        }

        return pow(Gaggp,2)/(96*pi)*pow(mA,3)*pow(1-pow(ma/mA,2),3);     
    }
    
    //From https://arxiv.org/abs/1611.01466
    double Gamma_dp_to_lepton(double mA, double ml, double eps){
        if(2*ml>mA)
            return 0;

        return pow(eps*G_ELEC,2)*sqrt(pow(mA,2)-4*ml*ml)*(mA*mA+2*ml*ml)/(12*pi*mA*mA); 
    }

    double Gamma_dp_to_hadrons(double mA, double eps){
        if(!rratio_loaded){
            Load_2D_Interpolation(rratio_filename,rratio);
            rratio_loaded=true;
        }
        return Gamma_dp_to_lepton(mA, MASS_MUON, eps)*rratio->Interpolate(mA*mA); 
    }

    //From https://arxiv.org/abs/0807.3279
    double Gamma_dp_to_3gamma(double mA, double eps, double ep){
        if(3*mA>MASS_ELECTRON){
            return 0;
        }
        return 17.0/288000.0/pow(pi,3)*pow(alphaEM,3)*ep*pow(mA,9)/pow(MASS_ELECTRON,8);
    }


    //This does not currently contain the R-Ratio. I will need to figure out a good way of including it at some point.
    double Gamma_dp(double mA, double ma, double Gagpg, double eps, double ep){ 
        return Gamma_dp_to_a_gamma( mA, ma, Gagpg) + Gamma_dp_to_lepton(mA, MASS_ELECTRON, eps) + Gamma_dp_to_lepton(mA, MASS_MUON, eps) + Gamma_dp_to_hadrons(mA, eps)+ Gamma_dp_to_3gamma( mA, eps, ep); 
    }

    double Br_dp_to_a_gamma(double mA, double ma, double Gagpg, double eps, double ep){
        /*cout << "Testing Br_dp_to_a_gamma\n";
        cout << Gamma_dp_to_a_gamma(mA, ma, Gagpg) << endl;
        cout << Gamma_dp_to_lepton(mA, MASS_MUON, eps) << endl;
        cout << rratio->Interpolate(mA*mA) << endl;
        cout << Gamma_dp(mA, ma, Gagpg, eps, ep) << endl;
        cout << Gamma_dp_to_a_gamma(mA, ma, Gagpg)/Gamma_dp(mA, ma, Gagpg, eps, ep) << endl;*/
        return Gamma_dp_to_a_gamma(mA, ma, Gagpg)/Gamma_dp(mA, ma, Gagpg, eps, ep);
    }

    double Br_dp_to_lepton(double mA, double ma, double ml, double Gagpg, double eps, double ep){
        return Gamma_dp_to_lepton(mA, ml, eps)/Gamma_dp(mA, ma, Gagpg, eps, ep);
    }

    //Uses rratio, might not be valid at higher s?
    double Br_dp_to_hadrons(double mA, double ma, double Gagpg, double eps, double ep){
        if(!rratio_loaded){
            Load_2D_Interpolation(rratio_filename,rratio);
            rratio_loaded=true;
        }
        return Gamma_dp_to_hadrons(mA,eps)/Gamma_dp(mA, ma, Gagpg, eps, ep);
    }

    double Br_dp_to_3gamma(double mA, double ma, double Gagpg, double eps, double ep){
        return Gamma_dp_to_3gamma(mA, eps, ep)/Gamma_dp(mA, ma, Gagpg, eps, ep);
    }
}//End of namespace Ax_DP

#include "DMgenerator.h"
#include "branchingratios.h"
#include "decay.h"
#include "constants.h"
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <exception>
//std::ofstream datalogpion("pionlog.dat",std::ios::out);

/*
 *
 *PI0 DECAY GEN
 *
 */

using std::cout;
using std::cerr;
using std::endl;
const int BURN_MAX = 1000;

pion_decay_gen::pion_decay_gen(double MV, double MX, double kap, double alp){
    set_model_params(MV, MX, kap, alp);
    chan_name="pi0_decay";
}

void pion_decay_gen::burn_in(int runs){
    double s, theta;
    for(int i=0; i<runs; i++)
       sample_dist(s, theta);
}

void pion_decay_gen::Evaluate_Branching_Ratio(){
    if(2*mx>mpi0){
        branchingratio = 0;
        cerr << chan_name << " forbidden by energy conservation.";
		throw std::domain_error("mx>mpi0/2, out of domain"); 
    }

    branchingratio = brpi0_to_gamma_dm_dm(mv, mx, kappa, alphaD); //Calculates the total branching ratio by integrating the d^2Br; this is the correct version, but we need to see if we can use the simpler on shell decay without MC sampling the distributions
    pmax = 0;//resetting pmax to zero, as new model parameters have been chosen.
    
    if(branchingratio<brpi0toVgamma(mv,mx,kappa,alphaD)*brV_to_dm_dm(mv, mx, kappa, alphaD)) //We shouldn't have the onshell larger than the total or else we are miscalculating something
            std::cerr << "Waring: Off-Shell branching ratio calculated at less than on-shell branching-ratio.\nOff-Shell Branching Ratio: " << branchingratio  << " On-Shell: " << brpi0toVgamma(mv,mx,kappa,alphaD)*brV_to_dm_dm(mv, mx, kappa, alphaD) << std::endl;

    if(branchingratio>brpi0toVgamma(mv,mx,kappa,alphaD)*brV_to_dm_dm(mv, mx, kappa, alphaD)*1.30){
                OFF_SHELL=true;
        if(mv*mv<=mpi0*mpi0 && mv*mv >= 4*mx*mx)
            pmax =  d2brpi0_to_gamma_dm_dm(mv, mx, kappa, alphaD, mv*mv, pi/2); //If we are offshell, we are dealing with a 3-body decay, so the kinematics are different and need MC sampling; Therefore, we need to use the off-shell Br to find the maximum probability
		else
        	burn_in(BURN_MAX);//skip if on shell available?
    }
    else //In the onshell case, we can treat the decay as 
        OFF_SHELL=false;
}

void pion_decay_gen::sample_dist(double& s, double& theta){
    while(true){
        s = Random::Flat(4*mx*mx,pow(mpi0,2));
        theta = Random::Flat(0,pi);
		double hold;
        if((hold=d2brpi0_to_gamma_dm_dm(mv, mx, kappa, alphaD, s, theta))>pmax*Random::Flat(0,1)){
            if(hold>pmax)
                pmax = hold;
            break;    
        }
    }
}

bool pion_decay_gen::GenDM(std::list<Particle>& vec, std::function<double(Particle&)> det_int, Particle& part){
    double intersect1=0;
    double intersect2=0;
    Particle meson = part;
    meson.name = "pion";

    Particle darkphoton(mv);//In off-shell case this is changed to sqrt(s)
    darkphoton.name = "V";
    Particle darkmatter1(mx);
    darkmatter1.name = "DM";
    Particle darkmatter2(mx);
    darkmatter2.name = "DM";

    if(OFF_SHELL&&!((mx*2<=mv)&&(mv<meson.m)&&(2*mx>=0.97*mv))){
		double s, theta;//theta is the angle relative to the gamma in the V* rest frame
        sample_dist(s, theta);
        darkphoton.Set_Mass(sqrt(s));
        DecayDM_Off_Shell(darkmatter1, darkmatter2, darkphoton, meson, theta);
    }
    else
        DecayDM(darkmatter1, darkmatter2, darkphoton, meson);
/*
    darkmatter1.report(cout);
    darkmatter2.report(cout);
    darkphoton.report(cout);
    meson.report(cout);
*/
    vec.push_back(meson);
 	intersect1=det_int(darkmatter1);
    intersect2=det_int(darkmatter2);

    if((intersect1)>0 || (intersect2)>0){
        vec.push_back(darkphoton);
        if(intersect1>0){
            vec.push_back(darkmatter1);
        }
        if(intersect2>0){
            vec.push_back(darkmatter2);
        }
        return true;
    }  
    else
        return false;
}
/*
 *
 *ETA DECAY GEN
 *
 */

eta_decay_gen::eta_decay_gen(double MV, double MX, double kap, double alp){
    set_model_params(MV, MX, kap, alp);
    chan_name="eta_decay";
}


void eta_decay_gen::burn_in(int runs){
    double s, theta;
    for(int i=0; i<runs; i++)
       sample_dist(s, theta);
}

void eta_decay_gen::Evaluate_Branching_Ratio(){
    if(2*mx>meta){
        branchingratio = 0;
        cerr << chan_name << " forbidden by energy conservation.";
        return;
           
    }
    
    branchingratio = breta_to_gamma_dm_dm(mv, mx, kappa, alphaD);
    //cout << branchingratio << endl;
	double onshellbr = bretatoVgamma(mv,mx,kappa,alphaD)*brV_to_dm_dm(mv, mx, kappa, alphaD);
    //cout << onshellbr << endl;
	pmax = 0;//resetting pmax to zero, as new model parameters have been chosen.
    cout << "Branching Ratio: " << branchingratio << " On Shell Br: " << onshellbr << " Br eta to V: " <<bretatoVgamma(mv,mx,kappa,alphaD) << " Br V to dmdm: " << brV_to_dm_dm(mv, mx, kappa, alphaD)<< endl;

    if(branchingratio<onshellbr)
            std::cerr << "Off-Shell Branching Ratio: " << branchingratio  << " On-Shell: " << bretatoVgamma(mv,mx,kappa,alphaD)*brV_to_dm_dm(mv, mx, kappa, alphaD) << std::endl;

    if(branchingratio>(onshellbr*1.30)){
        OFF_SHELL=true;
        if(mv<=meta && mv > 2*mx)
            pmax =  d2breta_to_gamma_dm_dm(mv, mx, kappa, alphaD, mv*mv, pi/2);
        burn_in(BURN_MAX);//skip if on-shell available?
    }
    else
        OFF_SHELL=false;
}

void eta_decay_gen::sample_dist(double& s, double& theta){
    while(true){
        s = Random::Flat(4*mx*mx,pow(meta,2));
        theta = Random::Flat(0,pi);
        double hold;
		if((hold=d2breta_to_gamma_dm_dm(mv, mx, kappa, alphaD, s, theta))>pmax*Random::Flat(0,1)){
            if(hold>pmax)
                pmax = hold;
            break;    
        }
    }
}

bool eta_decay_gen::GenDM(std::list<Particle>& vec, std::function<double(Particle&)> det_int, Particle& part){
    double intersect1=0;
    double intersect2=0;
    
    Particle meson = part;
    meson.name = "eta";

    Particle darkphoton(mv);//In off-shell case this is changed to sqrt(s)
    darkphoton.name = "V";
    Particle darkmatter1(mx);
    darkmatter1.name = "DM";
    Particle darkmatter2(mx);
    darkmatter2.name = "DM";

    if(OFF_SHELL&&!((mx*2<=mv)&&(mv<meson.m)&&(2*mx>=0.97*mv))){
        double s, theta;//theta is the angle relative to the gamma in the V* rest frame
        sample_dist(s, theta);
        darkphoton.Set_Mass(sqrt(s));
        DecayDM_Off_Shell(darkmatter1, darkmatter2, darkphoton, meson, theta);
    }
    else{
        DecayDM(darkmatter1, darkmatter2, darkphoton, meson);
    }

    intersect1=det_int(darkmatter1);
    intersect2=det_int(darkmatter2);
/*
    meson.report(std::cout);
    darkphoton.report(std::cout);
    darkmatter1.report(std::cout);
    darkmatter2.report(std::cout);
*/

    vec.push_back(meson);
    if((intersect1)>0 || (intersect2)>0){
		vec.push_back(darkphoton);
        if(intersect1>0){
            vec.push_back(darkmatter1);
        }
        if(intersect2>0){
            vec.push_back(darkmatter2);
        }
        return true;
    }	
    else
        return false;
}


/*
 *
 *ETA PRIME DECAY GEN
 *
 */
eta_prime_decay_gen::eta_prime_decay_gen(double MV, double MX, double kap, double alp){
    set_model_params(MV, MX, kap, alp);
    chan_name="etap_decay";
}


void eta_prime_decay_gen::burn_in(int runs){
    double s, theta;
    for(int i=0; i<runs; i++)
       sample_dist(s, theta);
}

void eta_prime_decay_gen::Evaluate_Branching_Ratio(){
    if(2*mx>metap){
        branchingratio = 0;
        cerr << chan_name << " forbidden by energy conservation.";
        return;
           
    }
    
    branchingratio = bretap_to_gamma_dm_dm(mv, mx, kappa, alphaD);
    //cout << branchingratio << endl;
	double onshellbr = br_eta_prime_to_V(mv,mx,kappa,alphaD)*brV_to_dm_dm(mv, mx, kappa, alphaD);
    //cout << onshellbr << endl;
	pmax = 0;//resetting pmax to zero, as new model parameters have been chosen.
    cout << "Branching Ratio: " << branchingratio << " On Shell Br: " << onshellbr << " Br etap to V: " <<br_eta_prime_to_V(mv,mx,kappa,alphaD) << " Br V to dmdm: " << brV_to_dm_dm(mv, mx, kappa, alphaD)<< endl;
    if(branchingratio<onshellbr)
            std::cerr << "Off-Shell Branching Ratio: " << branchingratio  << " On-Shell: " << br_eta_prime_to_V(mv,mx,kappa,alphaD)*brV_to_dm_dm(mv, mx, kappa, alphaD) << std::endl;

    if(branchingratio>(onshellbr*1.30)){
        OFF_SHELL=true;
        if(mv<=metap && mv > 2*mx)
            pmax =  d2bretap_to_gamma_dm_dm(mv, mx, kappa, alphaD, mv*mv, pi/2);
        burn_in(BURN_MAX);//skip if on-shell available?
    }
    else
        OFF_SHELL=false;
}

void eta_prime_decay_gen::sample_dist(double& s, double& theta){
    while(true){
        s = Random::Flat(4*mx*mx,pow(metap,2));
        theta = Random::Flat(0,pi);
        double hold;
		if((hold=d2bretap_to_gamma_dm_dm(mv, mx, kappa, alphaD, s, theta))>pmax*Random::Flat(0,1)){
            if(hold>pmax)
                pmax = hold;
            break;    
        }
    }
}

bool eta_prime_decay_gen::GenDM(std::list<Particle>& vec, std::function<double(Particle&)> det_int, Particle& part){
    double intersect1=0;
    double intersect2=0;
    
    Particle meson = part;
    meson.name = "etap";

    Particle darkphoton(mv);//In off-shell case this is changed to sqrt(s)
    darkphoton.name = "V";
    Particle darkmatter1(mx);
    darkmatter1.name = "DM";
    Particle darkmatter2(mx);
    darkmatter2.name = "DM";

    if(OFF_SHELL&&!((mx*2<=mv)&&(mv<meson.m)&&(2*mx>=0.97*mv))){
        double s, theta;//theta is the angle relative to the gamma in the V* rest frame
        sample_dist(s, theta);
        darkphoton.Set_Mass(sqrt(s));
        DecayDM_Off_Shell(darkmatter1, darkmatter2, darkphoton, meson, theta);
    }
    else{
        DecayDM(darkmatter1, darkmatter2, darkphoton, meson);
    }

    intersect1=det_int(darkmatter1);
    intersect2=det_int(darkmatter2);
/*
    meson.report(std::cout);
    darkphoton.report(std::cout);
    darkmatter1.report(std::cout);
    darkmatter2.report(std::cout);
*/

    vec.push_back(meson);
    if((intersect1)>0 || (intersect2)>0){
		vec.push_back(darkphoton);
        if(intersect1>0){
            vec.push_back(darkmatter1);
        }
        if(intersect2>0){
            vec.push_back(darkmatter2);
        }
        return true;
    }	
    else
        return false;
}

/*
 *
 *OMEGA TO PI0 V DECAY GEN
 *
 */

omega_pi0_decay_gen::omega_pi0_decay_gen(double MV, double MX, double kap, double alp){
    set_model_params(MV, MX, kap, alp);
    chan_name="omega_pi0_decay";
}


void omega_pi0_decay_gen::burn_in(int runs){
    double s, theta;
    for(int i=0; i<runs; i++)
       sample_dist(s, theta);
}

void omega_pi0_decay_gen::Evaluate_Branching_Ratio(){
    if(2*mx>momega-mpi0){
        branchingratio = 0;
        cerr << chan_name << " forbidden by energy conservation.";
        return;
           
    }
    
    branchingratio = bromega_to_pi0_dm_dm(mv, mx, kappa, alphaD);
    //cout << branchingratio << endl;
	double onshellbr = bromegatoVpi0(mv,mx,kappa,alphaD)*brV_to_dm_dm(mv, mx, kappa, alphaD);
    //cout << onshellbr << endl;
	pmax = 0;//resetting pmax to zero, as new model parameters have been chosen.
    cout << "Branching Ratio: " << branchingratio << " On Shell Br: " << onshellbr << " Br omega to V: " <<bromegatoVpi0(mv,mx,kappa,alphaD) << " Br V to dmdm: " << brV_to_dm_dm(mv, mx, kappa, alphaD)<< endl;

    if(branchingratio<onshellbr)
            std::cerr << "Off-Shell Branching Ratio: " << branchingratio  << " On-Shell: " << bromegatoVpi0(mv,mx,kappa,alphaD)*brV_to_dm_dm(mv, mx, kappa, alphaD) << std::endl;

    if(branchingratio>(onshellbr*1.30)){
        OFF_SHELL=true;
        if(mv<=momega-mpi0 && mv > 2*mx)
            pmax =  d2bromega_to_pi0_dm_dm(mv, mx, kappa, alphaD, mv*mv, pi/2);
        burn_in(BURN_MAX);//skip if on-shell available?
    }
    else
        OFF_SHELL=false;
}

void omega_pi0_decay_gen::sample_dist(double& s, double& theta){
    while(true){
        s = Random::Flat(4*mx*mx,pow(momega-mpi0,2));
        theta = Random::Flat(0,pi);
        double hold;
		if((hold=d2bromega_to_pi0_dm_dm(mv, mx, kappa, alphaD, s, theta))>pmax*Random::Flat(0,1)){
            if(hold>pmax)
                pmax = hold;
            break;    
        }
    }
}

bool omega_pi0_decay_gen::GenDM(std::list<Particle>& vec, std::function<double(Particle&)> det_int, Particle& part){
    double intersect1=0;
    double intersect2=0;
    
    Particle meson = part;
    meson.name = "omega";

    Particle darkphoton(mv);//In off-shell case this is changed to sqrt(s)
    darkphoton.name = "V";
    Particle darkmatter1(mx);
    darkmatter1.name = "DM";
    Particle darkmatter2(mx);
    darkmatter2.name = "DM";

    if(OFF_SHELL&&!((mx*2<=mv)&&(mv<momega-mpi0)&&(2*mx>=0.97*mv))){
        double s, theta;//theta is the angle relative to the pi0 in the V* rest frame
        sample_dist(s, theta);
        darkphoton.Set_Mass(sqrt(s));
        DecayDM_Off_Shell(darkmatter1, darkmatter2, darkphoton, meson, theta, mpi0);
    }
    else{
        DecayDM(darkmatter1, darkmatter2, darkphoton, meson, mpi0);
    }

    intersect1=det_int(darkmatter1);
    intersect2=det_int(darkmatter2);
/*
    meson.report(std::cout);
    darkphoton.report(std::cout);
    darkmatter1.report(std::cout);
    darkmatter2.report(std::cout);
*/

    vec.push_back(meson);
    if((intersect1)>0 || (intersect2)>0){
		vec.push_back(darkphoton);
        if(intersect1>0){
            vec.push_back(darkmatter1);
        }
        if(intersect2>0){
            vec.push_back(darkmatter2);
        }
        return true;
    }	
    else
        return false;
}

/*
 *
 *RHO DECAY GEN
 *
 */



rho_decay_gen::rho_decay_gen(double MV, double MX, double kap, double alp){
    if(MV<=2*MX)
        std::cerr << "invalid model parameters. M_A <= 2*M_DM\n";
    set_model_params(MV, MX, kap, alp);
    chan_name="rho_decay";
    OFF_SHELL = true;
}

void rho_decay_gen::Evaluate_Branching_Ratio(){
    branchingratio = brrho_to_V(mv, mx, kappa,alphaD)*brV_to_dm_dm(mv,mx,kappa,alphaD);
}

bool rho_decay_gen::GenDM(std::list<Particle>& vec, std::function<double(Particle&)> det_int, Particle& part ){
    double intersect1=0;
    double intersect2=0;
    
    Particle meson = part;
    meson.name = "rho";

    Particle darkphoton(mv);//In off-shell case this is changed to sqrt(s)
    darkphoton.name = "V";
    Particle darkmatter1(mx);
    darkmatter1.name = "DM";
    Particle darkmatter2(mx);
    darkmatter2.name = "DM";
    
    darkphoton.ThreeMomentum(meson.px, meson.py, meson.pz);//Omega oscillates into V

    TwoBodyDecay(darkphoton, darkmatter1, darkmatter2);
    intersect1=det_int(darkmatter1);
    intersect2=det_int(darkmatter2);
    vec.push_back(meson);
    if((intersect1)>0 || (intersect2)>0){
        vec.push_back(darkphoton);
        if(intersect1>0){
            vec.push_back(darkmatter1);
        }
        if(intersect2>0){
            vec.push_back(darkmatter2);
        }
        return true;
    }
    else
        return false;
}

/*
 *
 *OMEGA DECAY GEN
 *
 */


omega_decay_gen::omega_decay_gen(double MV, double MX, double kap, double alp){
    if(MV<=2*MX)
        std::cerr << "invalid model parameters. M_A <= 2*M_DM\n";
    set_model_params(MV, MX, kap, alp);
    chan_name="omega_decay";
    OFF_SHELL = true;
}

void omega_decay_gen::Evaluate_Branching_Ratio(){
    branchingratio = bromega_to_V(mv, mx, kappa,alphaD)*brV_to_dm_dm(mv,mx,kappa,alphaD);
}

bool omega_decay_gen::GenDM(std::list<Particle>& vec, std::function<double(Particle&)> det_int, Particle& part ){
    double intersect1=0;
    double intersect2=0;
    
    Particle meson = part;
    meson.name = "omega";

    Particle darkphoton(mv);//In off-shell case this is changed to sqrt(s)
    darkphoton.name = "V";
    Particle darkmatter1(mx);
    darkmatter1.name = "DM";
    Particle darkmatter2(mx);
    darkmatter2.name = "DM";
    
    darkphoton.ThreeMomentum(meson.px, meson.py, meson.pz);//Omega oscillates into V

    TwoBodyDecay(darkphoton, darkmatter1, darkmatter2);
    intersect1=det_int(darkmatter1);
    intersect2=det_int(darkmatter2);
    vec.push_back(meson);
    if((intersect1)>0 || (intersect2)>0){
        vec.push_back(darkphoton);
        if(intersect1>0){
            vec.push_back(darkmatter1);
        }
        if(intersect2>0){
            vec.push_back(darkmatter2);
        }
        return true;
    }
    else
        return false;
}

/*
 *
 *PHI DECAY GEN
 *
 */


phi_decay_gen::phi_decay_gen(double MV, double MX, double kap, double alp){
    if(MV<=2*MX)
        std::cerr << "invalid model parameters. M_A <= 2*M_DM\n";
    set_model_params(MV, MX, kap, alp);
    chan_name="phi_decay";
    OFF_SHELL = true;
}

void phi_decay_gen::Evaluate_Branching_Ratio(){
    branchingratio = brphi_to_V(mv, mx, kappa,alphaD)*brV_to_dm_dm(mv,mx,kappa,alphaD);
}

bool phi_decay_gen::GenDM(std::list<Particle>& vec, std::function<double(Particle&)> det_int, Particle& part){
    double intersect1=0;
    double intersect2=0;
    
    Particle meson = part;
    meson.name = "phi";

    Particle darkphoton(mv);//In off-shell case this is changed to sqrt(s)
    darkphoton.name = "V";
    Particle darkmatter1(mx);
    darkmatter1.name = "DM";
    Particle darkmatter2(mx);
    darkmatter2.name = "DM";
    
    darkphoton.ThreeMomentum(meson.px, meson.py, meson.pz);//Omega oscillates into V

    TwoBodyDecay(darkphoton, darkmatter1, darkmatter2);
    intersect1=det_int(darkmatter1);
    intersect2=det_int(darkmatter2);
    vec.push_back(meson);
    if((intersect1)>0 || (intersect2)>0){
        vec.push_back(darkphoton);
        if(intersect1>0){
            vec.push_back(darkmatter1);
        }
        if(intersect2>0){
            vec.push_back(darkmatter2);
        }
        return true;
    }
    else
        return false;
}

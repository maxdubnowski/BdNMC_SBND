#include "decay.h"
#include "constants.h"
#include <iostream>
#include <fstream>
#include "Kinematics.h"


//std::ofstream datalog_decay("decaylog.dat",std::ios::out);

using std::cout; using std::endl;

// two body decay of parent ->  daughter + X (e.g. Pi0 -> gamma + V)
// output momentum of daughter particle in the lab frame
void DecayDP(Particle &daughter, Particle &parent){
	double pdx, pdy, pdz, Ed, pd;
	double thetad, phid;		
	double lam;	
	thetad = acos(-1+2*Random::Flat(0,1));
	phid = Random::Flat(0,2.0*pi*Random::Flat(0,1));
	double Md, Mp;
	Md = daughter.m;
	Mp = parent.m;
	lam = lambda(1,Md*Md/Mp/Mp,0);
	Ed = Mp/2.0*(1.0+Md*Md/Mp/Mp);
	pd = Mp/2.0*sqrt(lam);
	pdx = pd*sin(thetad)*cos(phid);
	pdy = pd*sin(thetad)*sin(phid);
	pdz = pd*cos(thetad);
	daughter.FourMomentum(pdx,pdy,pdz,Ed);
	// boost darkphoton to lab frame
	daughter.Lorentz(parent);
	Link_Particles(parent,daughter);	
}
// cascade decay for parent -> mediator + X, mediator > daughter1 + daughter 2
//This assumes no meaningful propagation before the decay occurs
//The mediator is transverse, made by a pseudoscalar with a photon or by an omega with a pi0, and
//scalar dark matter follows sin^2(theta) around the mediator's direction, as in the off-shell case.
void DecayDM(Particle &daughter1, Particle &daughter2, Particle &mediator, Particle &parent, double recoil){
	double thetad;
	do{
		thetad = Random::Flat(0,pi);
	}while(pow(sin(thetad),3)<Random::Flat(0,1));
	DecayDM_Off_Shell(daughter1, daughter2, mediator, parent, thetad, recoil);
}

//isotropic decay for parent -> daughter1 + daughter2
void TwoBodyDecay(Particle &parent, Particle &daughter1, Particle &daughter2){
    double thetad = acos(Random::Flat(-1,1));
    double phid = Random::Flat(0,1)*2*pi;
    double mom = TriangleFunc(parent.m, daughter1.m, daughter2.m);
    daughter1.ThreeMomentum(mom*sin(thetad)*cos(phid),mom*sin(thetad)*sin(phid),mom*cos(thetad));
    daughter2.ThreeMomentum(-mom*sin(thetad)*cos(phid),-mom*sin(thetad)*sin(phid),-mom*cos(thetad));
    daughter1.Lorentz(parent);
    daughter2.Lorentz(parent);
	Link_Particles(parent,daughter1);
	Link_Particles(parent,daughter2);
}

//Non-isotropic decay for parent -> daughter1 + daughter2.
void TwoBodyDecay(Particle &parent, Particle &daughter1, Particle &daughter2, double thetad){
    double phid = Random::Flat(0,1)*2*pi;
    double mom = TriangleFunc(parent.m, daughter1.m, daughter2.m);
    daughter1.ThreeMomentum(mom*sin(thetad)*cos(phid),mom*sin(thetad)*sin(phid),mom*cos(thetad));
    daughter2.ThreeMomentum(-mom*sin(thetad)*cos(phid),-mom*sin(thetad)*sin(phid),-mom*cos(thetad));
    daughter1.Lorentz(parent);
    daughter2.Lorentz(parent);
	Link_Particles(parent,daughter1);
	Link_Particles(parent,daughter2);
}

void TwoBodyDecay(Particle &parent, Particle &daughter1, Particle &daughter2, double thetad, double phid){
    double mom = TriangleFunc(parent.m, daughter1.m, daughter2.m);
    daughter1.ThreeMomentum(mom*sin(thetad)*cos(phid),mom*sin(thetad)*sin(phid),mom*cos(thetad));
    daughter2.ThreeMomentum(-mom*sin(thetad)*cos(phid),-mom*sin(thetad)*sin(phid),-mom*cos(thetad));
    daughter1.Lorentz(parent);
    daughter2.Lorentz(parent);
	Link_Particles(parent,daughter1);
	Link_Particles(parent,daughter2);
}

/*I should check that this is handled properly. Not quite sure that it is, though
it probably won't change very much if the angle is handled differently.
*/
//recoil is the mass of X, zero for a photon
void DecayDM_Off_Shell(Particle &daughter1, Particle &daughter2, Particle &mediator, Particle &parent, double theta, double recoil){
    TwoBodyDecay(mediator, daughter1, daughter2, theta);
    mediator.ThreeMomentum(0,0,TriangleFunc(parent.m,mediator.m,recoil));
    daughter1.Lorentz(mediator);
    daughter2.Lorentz(mediator);
    double mtheta=acos(Random::Flat(-1,1));
    double mphi = Random::Flat(0,1)*2*pi;
    //tilt away from z first (about y), then turn about z; the other order leaves V in the x-z plane
    mediator.Rotate_y(mtheta);
    mediator.Rotate_z(mphi);
    daughter1.Rotate_y(mtheta);
    daughter1.Rotate_z(mphi);
    daughter2.Rotate_y(mtheta);
    daughter2.Rotate_z(mphi);
    mediator.Lorentz(parent);
    daughter1.Lorentz(parent);
    daughter2.Lorentz(parent);
	Link_Particles(parent,mediator);
	Link_Particles_Immediate(mediator,daughter1);
	Link_Particles_Immediate(mediator,daughter2);
}

void Meson_Capture_Off_Shell(Particle &daughter1, Particle &daughter2, Particle &mediator, double theta){
    double thetad = mediator.Theta();
    double phid = mediator.Phi();
    mediator.Rotate_y(-phid);
    mediator.Rotate_z(-thetad);
    TwoBodyDecay(mediator, daughter1, daughter2, theta); 
    mediator.Rotate_z(thetad);
    mediator.Rotate_y(phid);
    daughter1.Rotate_z(thetad);
    daughter1.Rotate_y(phid);
    daughter2.Rotate_z(thetad);
    daughter2.Rotate_y(phid);
	Link_Particles(mediator,daughter1);
	Link_Particles(mediator,daughter2);
}

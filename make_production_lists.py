"""Makes the particle lists that BdNMC reads from the G4BNB meson files (px py pz [GeV] x y z [cm] t [ns] weight).

    python make_production_lists.py input_dir output_dir [--no-harp] [--weights]

input_dir holds output_pi0.txt, output_eta.txt and output_etap.txt. Compared with the earlier lists:
  - rows with momentum -9999 are dropped, and an eta or eta' that decays to several pi0 is written once
  - pi0 made in the beryllium target above 1.5 GeV are scaled to the HARP measurement (skip with --no-harp)
  - the proton brem vertices are those of the primary protons, not of all pi0
  - there is a list of omegas, with the momenta measured in pp collisions
  - --weights applies the weight column of the G4BNB files (off, because its meaning is not settled)
The values for the parameter file are printed at the end.
"""
import sys
import numpy as np

rng = np.random.default_rng(1)
mass = {"pi0": 0.1349768, "eta": 0.547862, "etap": 0.95778}
pi0_per_POT = 3.35
omega_per_POT = 0.050  #1.5 mb (as rho0 at sqrt(s) = 4.3 GeV, Blobel et al., PLB 48, 73) over 29.5 mb
etap_suppression = 0.25  #Geant4 10.4 makes too many eta': JETSET without suppression is 4 times above ALEPH (PLB 292, 210)

# Beryllium target
length, lambda_int = 71.1, 42.1  #cm
interacting = 1 - np.exp(-length/lambda_int)


def bunch_time(n):
    """81 bunches, 18.936 ns apart and 1.308 ns wide, arXiv:2304.02076. In ns."""
    return 18.936*rng.integers(0, 81, n) + np.abs(rng.normal(0, 1.308, n))


def sanford_wang(p, th, c, pB=8.9):
    """d2sigma/dp/dOmega in mb/(GeV sr), fits to HARP and E910 of the MiniBooNE flux paper, arXiv:0806.1449"""
    return c[0]*p**c[1]*np.maximum(1 - p/(pB-c[8]), 0)*np.exp(-c[2]*p**c[3]/pB**c[4] - c[5]*th*(p - c[6]*pB*np.cos(th)**c[7]))


piplus = [220.7, 1.080, 1.000, 1.978, 1.32, 5.572, 0.0868, 9.686, 1]
piminus = [213.7, 0.9379, 5.454, 1.210, 1.284, 4.781, 0.07338, 8.329, 1]


def harp_weight(p, th, n_POT):
    """(pi+ + pi-)/2 of HARP over the number of pi0 in the list, in bins of p and theta"""
    pbins = [1.5, 2, 2.5, 3, 3.5, 4, 5, 7.9]
    tbins = [0, 0.03, 0.06, 0.1, 0.15, 0.21, 0.3]
    sigma_inel = 9.0122/(0.60221*77.8)*1e3  #mb, beryllium
    w = np.ones(len(p))
    for p0, p1 in zip(pbins, pbins[1:]):
        for t0, t1 in zip(tbins, tbins[1:]):
            P, T = np.meshgrid(np.linspace(p0, p1, 50), np.linspace(t0, t1, 50), indexing="ij")
            f = (sanford_wang(P, T, piplus) + sanford_wang(P, T, piminus))/2*2*np.pi*np.sin(T)
            harp = f.mean()*(p1-p0)*(t1-t0)/sigma_inel*interacting*n_POT
            cut = (p > p0) & (p <= p1) & (th > t0) & (th <= t1)
            if cut.sum() > 0:
                w[cut] = max(1, harp/cut.sum())  #HARP is the first interaction only, so never scale down
    return w


indir, outdir = sys.argv[1:3]
total = {}
for meson in ["pi0", "eta", "etap"]:
    d = np.fromfile("%s/output_%s.txt" % (indir, meson), sep=" ").reshape(-1, 8)
    n_rows = len(d)
    d = d[d[:, 0] > -9000]
    if meson != "pi0":
        d = d[np.r_[True, np.any(np.diff(d[:, :6], axis=0) != 0, axis=1)]]  #copies follow each other
    w = np.clip(d[:, 7], 0, None) if "--weights" in sys.argv else np.ones(len(d))
    if meson == "pi0":
        n_POT = w.sum()/pi0_per_POT
        if "--no-harp" not in sys.argv:
            p = np.sqrt((d[:, :3]**2).sum(axis=1))
            target = (np.hypot(d[:, 3], d[:, 4]) < 0.6) & (d[:, 5] > -1) & (d[:, 5] < length+1)
            w[target] *= harp_weight(p[target], np.arccos(d[target, 2]/p[target]), n_POT)
    # turn weights into copies, each turned about the beam by a random angle
    copies = np.floor(w + rng.uniform(size=len(w))).astype(int)
    first = np.r_[True, np.repeat(np.arange(len(d)), copies)[1:] != np.repeat(np.arange(len(d)), copies)[:-1]]
    d = np.repeat(d, copies, axis=0)
    phi = np.where(first, 0, rng.uniform(0, 2*np.pi, len(d)))
    px, py = d[:, 0]*np.cos(phi) - d[:, 1]*np.sin(phi), d[:, 0]*np.sin(phi) + d[:, 1]*np.cos(phi)
    E = np.sqrt((d[:, :3]**2).sum(axis=1) + mass[meson]**2)
    out = np.c_[px, py, d[:, 2], E, d[:, 3:6]/100, (d[:, 6] + bunch_time(len(d)))*1e-9]
    np.savetxt("%s/%s_information_BNBStructure.txt" % (outdir, meson), out[rng.permutation(len(out))], fmt="%.6e")
    total[meson] = len(d)/n_POT
    print("%s: %d rows read, %d written, %.4f per POT" % (meson, n_rows, len(d), total[meson]))

# Primary protons: those that miss the target interact in the absorber at 50 m (iron)
n = 1000000
mp, E_beam = 0.938272, 8.9
P_beam = np.sqrt(E_beam**2 - mp**2)
u = rng.uniform(size=n)
z = np.where(u < interacting, -lambda_int*np.log(1-u), 5000 - 16.8*np.log(rng.uniform(size=n)))
t = z/(29.979*P_beam/E_beam) + bunch_time(n)
np.savetxt("%s/pbrem_information_BNBStructure.txt" % outdir, np.c_[t*1e-9, 0*z, 0*z, z/100], fmt="%.6e")

# Omegas from the primary protons: dN/(dy dpt2) ~ (1-x)^3*exp(-2.6*pt2) with x = E/Emax in the center of mass
# frame, as measured for rho0 and omega in pp collisions (same formula as omega_spectrum in Proton_Brem_Distribution.cpp)
m = 0.78265
s = 2*mp*(E_beam + mp)
Emax = (s + m**2 - 4*mp**2)/(2*np.sqrt(s))
pt2 = -np.log(rng.uniform(size=n))/2.6
mt = np.sqrt(m**2 + pt2)
y = rng.uniform(-1, 1, n)*np.arccosh(Emax/m)
keep = np.maximum(1 - mt*np.cosh(y)/Emax, 0)**3 > rng.uniform(size=n)*(1 - m/Emax)**3
y = y + np.arctanh(P_beam/(E_beam + mp))
phi = rng.uniform(0, 2*np.pi, n)
np.savetxt("%s/omega_information_BNBStructure.txt" % outdir, np.c_[np.sqrt(pt2)*np.cos(phi), np.sqrt(pt2)*np.sin(phi),
           mt*np.sinh(y), mt*np.cosh(y), 0*z, 0*z, z/100, t*1e-9][keep], fmt="%.6e")

print("\nFor the parameter file:")
print("pi0_per_POT %.3f" % total["pi0"])
print("eta_decay   meson_per_pi0 %.4f" % (total["eta"]/total["pi0"]))
print("etap_decay  meson_per_pi0 %.4f" % (total["etap"]/total["pi0"]*etap_suppression))
print("omega_pi0_decay and proton_brem_QRA_omega   meson_per_pi0 %.4f" % (omega_per_POT/total["pi0"]))

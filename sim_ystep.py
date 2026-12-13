# Y-junction alone, stepped arms, mirror symmetry.  Usage: python sim_ystep.py <0=TE0|1=TE1> <res> [angle] [Ns]
import sys, time, numpy as np, meep as mp
par, res = int(sys.argv[1]), int(sys.argv[2])
ang = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
Ns  = int(sys.argv[4]) if len(sys.argv) > 4 else 320
f0 = 1/1.55
Si, SiO2 = mp.Medium(index=3.40), mp.Medium(index=1.45)
dpml, w, wb, Ly, th = 1.0, 0.42, 0.21, 40.0, np.radians(ang)
sx, sy = 2*dpml + 3 + Ly + 4, 6.0
x0 = -sx/2
xs, xin, xY0 = x0 + dpml + 0.5, x0 + dpml + 1.5, x0 + dpml + 3.0
xY1 = xY0 + Ly; xout = xY1 + 2.0
yend = wb/2 + Ly*np.tan(th); dz = Ly/Ns
geom = [mp.Block(center=mp.Vector3((x0 + xY0)/2, 0), size=mp.Vector3(xY0 - x0, w), material=Si)]
for s in (+1, -1):
    for k in range(Ns):
        zc = (k + 0.5)*dz
        geom.append(mp.Block(center=mp.Vector3(xY0 + zc, s*(wb/2 + zc*np.tan(th))), size=mp.Vector3(dz, wb), material=Si))
    geom.append(mp.Block(center=mp.Vector3((xY1 + sx/2)/2, s*yend), size=mp.Vector3(sx/2 - xY1, wb), material=Si))
parity = mp.ODD_Z + (mp.EVEN_Y if par == 0 else mp.ODD_Y)
Ymon = sy - 2*dpml
src = [mp.EigenModeSource(mp.GaussianSource(f0, fwidth=0.1*f0), center=mp.Vector3(xs, 0),
                          size=mp.Vector3(0, Ymon), eig_band=1, eig_parity=parity)]
sim = mp.Simulation(cell_size=mp.Vector3(sx, sy), geometry=geom, sources=src, boundary_layers=[mp.PML(dpml)],
                    resolution=res, default_material=SiO2, symmetries=[mp.Mirror(mp.Y, phase=(+1 if par == 0 else -1))])
m_in  = sim.add_mode_monitor(f0, 0, 1, mp.ModeRegion(center=mp.Vector3(xin, 0),  size=mp.Vector3(0, Ymon)))
m_out = sim.add_mode_monitor(f0, 0, 1, mp.ModeRegion(center=mp.Vector3(xout, 0), size=mp.Vector3(0, Ymon)))
f_out = sim.add_flux(f0, 0, 1, mp.FluxRegion(center=mp.Vector3(xout, 0), size=mp.Vector3(0, Ymon)))
t0 = time.time()
sim.run(until_after_sources=mp.stop_when_fields_decayed(50, mp.Ez, mp.Vector3(xout, yend), 1e-6))
a_in  = sim.get_eigenmode_coefficients(m_in,  [1], eig_parity=parity).alpha
a_out = sim.get_eigenmode_coefficients(m_out, [1], eig_parity=parity).alpha
inc = abs(a_in[0, 0, 0])**2
R, Tsup, Ttot = abs(a_in[0, 0, 1])**2/inc, abs(a_out[0, 0, 0])**2/inc, mp.get_fluxes(f_out)[0]/inc
print(f"\n=== STEPPED Y, TE{par}, res {res}, angle {ang}, Ns {Ns}, {time.time()-t0:.0f} s ===  R={R:.2e} T={Tsup:.4f}")
np.savez(f"fdtdYstep_TE{par}_res{res}_ang{ang}_Ns{Ns}.npz", R=R, Tsup=Tsup, Ttot=Ttot)

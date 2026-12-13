# Full device: stem -> lossy filter (83 µm) -> stepped 1° Y -> arms.  Usage: python sim_fdtd.py <band 1|2> <resolution>
import sys, time, numpy as np, meep as mp
band, res = int(sys.argv[1]), int(sys.argv[2])
f0 = 1/1.55
Si, SiO2 = mp.Medium(index=3.40), mp.Medium(index=1.45)
lossy = mp.Medium(epsilon=1.0, E_susceptibilities=[mp.DrudeSusceptibility(frequency=1.0, gamma=3.054, sigma=8.36)])
print("absorber eps at f0:", lossy.epsilon(f0)[0, 0], "  target: (0.1425+4.06j)")

dpml, w, wb, g, t = 1.0, 0.42, 0.21, 0.21, 0.50
L, Ly, th, Ns = 83.0, 40.0, np.radians(1.0), 640
sx, sy = 133.0, 6.0
x0 = -sx/2
xs, xin = x0 + dpml + 0.5, x0 + dpml + 1.5
xL0 = x0 + dpml + 3.0; xL1 = xL0 + L
xmid, xY0 = xL1 + 1.0, xL1 + 2.0
xY1 = xY0 + Ly; xout = xY1 + 2.0
yend = wb/2 + Ly*np.tan(th); dz = Ly/Ns

geom = [mp.Block(center=mp.Vector3((x0 + xY0)/2, 0), size=mp.Vector3(xY0 - x0, w), material=Si)]
for s in (+1, -1):
    geom.append(mp.Block(center=mp.Vector3((xL0 + xL1)/2, s*(w/2 + g + t/2)), size=mp.Vector3(L, t), material=lossy))
    for k in range(Ns):
        zc = (k + 0.5)*dz
        geom.append(mp.Block(center=mp.Vector3(xY0 + zc, s*(wb/2 + zc*np.tan(th))), size=mp.Vector3(dz, wb), material=Si))
    geom.append(mp.Block(center=mp.Vector3((xY1 + sx/2)/2, s*yend), size=mp.Vector3(sx/2 - xY1, wb), material=Si))

Ymon = sy - 2*dpml
src = [mp.EigenModeSource(mp.GaussianSource(f0, fwidth=0.1*f0), center=mp.Vector3(xs, 0),
                          size=mp.Vector3(0, Ymon), eig_band=band, eig_parity=mp.ODD_Z)]
sim = mp.Simulation(cell_size=mp.Vector3(sx, sy), geometry=geom, sources=src,
                    boundary_layers=[mp.PML(dpml)], resolution=res, default_material=SiO2)
m_in  = sim.add_mode_monitor(f0, 0, 1, mp.ModeRegion(center=mp.Vector3(xin, 0),  size=mp.Vector3(0, Ymon)))
m_mid = sim.add_mode_monitor(f0, 0, 1, mp.ModeRegion(center=mp.Vector3(xmid, 0), size=mp.Vector3(0, Ymon)))
m_up  = sim.add_mode_monitor(f0, 0, 1, mp.ModeRegion(center=mp.Vector3(xout, +0.8), size=mp.Vector3(0, 1.4)))
m_lo  = sim.add_mode_monitor(f0, 0, 1, mp.ModeRegion(center=mp.Vector3(xout, -0.8), size=mp.Vector3(0, 1.4)))
f_out = sim.add_flux(f0, 0, 1, mp.FluxRegion(center=mp.Vector3(xout, 0), size=mp.Vector3(0, Ymon)))
d_line = sim.add_dft_fields([mp.Ez], f0, 0, 1, center=mp.Vector3(xout, 0), size=mp.Vector3(0, Ymon))
d_map  = sim.add_dft_fields([mp.Ez], f0, 0, 1, center=mp.Vector3(), size=mp.Vector3(sx - 2*dpml, Ymon))

t0 = time.time()
sim.run(until_after_sources=mp.stop_when_fields_decayed(50, mp.Ez, mp.Vector3(xout, yend), 1e-6))
a_in  = sim.get_eigenmode_coefficients(m_in,  [1, 2], eig_parity=mp.ODD_Z).alpha
a_mid = sim.get_eigenmode_coefficients(m_mid, [1, 2], eig_parity=mp.ODD_Z).alpha
a_up  = sim.get_eigenmode_coefficients(m_up,  [1], eig_parity=mp.ODD_Z).alpha[0, 0, 0]
a_lo  = sim.get_eigenmode_coefficients(m_lo,  [1], eig_parity=mp.ODD_Z).alpha[0, 0, 0]
inc = abs(a_in[band-1, 0, 0])**2
R = [abs(a_in[k, 0, 1])**2/inc for k in range(2)]
Tmid = [abs(a_mid[k, 0, 0])**2/inc for k in range(2)]
Tup, Tlo = abs(a_up)**2/inc, abs(a_lo)**2/inc
Ttot = mp.get_fluxes(f_out)[0]/inc
ez_line = sim.get_dft_array(d_line, mp.Ez, 0)
y_line = np.linspace(-Ymon/2, Ymon/2, len(ez_line))
phase = np.degrees(np.angle(ez_line[np.argmin(abs(y_line - yend))] / ez_line[np.argmin(abs(y_line + yend))]))
print(f"\n=== TE{band-1} in, resolution {res}, runtime {time.time()-t0:.0f} s ===")
print(f"R={R}  Tmid={Tmid}  arms={Tup:.4f}/{Tlo:.4f}  phase={phase:.1f}  Ttot={Ttot:.4f}")
np.savez(f"fdtdstep_TE{band-1}_res{res}.npz", R=R, Tmid=Tmid, Tup=Tup, Tlo=Tlo, Ttot=Ttot, phase=phase,
         ez_map=sim.get_dft_array(d_map, mp.Ez, 0), sx=sx, Ymon=Ymon, dpml=dpml)

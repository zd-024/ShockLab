# ShockLab: nozzle sizing, regenerative heat rejection and shock-diamond plumes

AME 310 final project, Interactive Thermodynamics Virtual Laboratory (MATLAB).

An interactive app that takes a working gas and chamber conditions, sizes a rocket nozzle for optimal expansion at a chosen
design altitude, estimates the heat that must be rejected through the wall (regenerative cooling), and runs a 2-D axisymmetric
Euler solver of the flow inside the nozzle and in the exhaust plume. The plume is analysed for shock-diamond spacing, Mach-disk
position, stagnation-pressure loss and entropy rise, in steady operation, during a valve pulse (start-up and shutdown) and
during a climb through the atmosphere. Results can be overlaid on STAR-CCM+ centreline exports.

## Run it

1. Open MATLAB (R2022b or newer, no toolboxes required) and set the current folder to this folder.
2. Type `shocklab` and press Enter. The app opens maximized on the **Start** tab. The window has a menu bar (File, Go, Run, Help with Ctrl shortcuts), a sidebar of tabs and clickable workflow cards on the Start page. A bar at the top shows the current engine, holds the ambient pressure shared by every tab, and has **Back / Next step** buttons: follow the tabs 1 Engine, 2 Cooling, 3 Plume, 4 Start-up, 5 Test stand, 6 Altitude, then the Results hub. STAR-CCM+ comparison is an optional last tab.
3. Press **Open the Results hub** (Start tab) for a guided tour of every graph. Each of its 15 pages shows the graphs (nozzle geometry, Mach, numerical schlieren, pressure, temperature, centreline, stagnation-pressure recovery, mesh and refinement study, convergence, heat rejection, pulse, test-fire, altitude, STAR-CCM+ comparison) next to what you see, how to read it, the governing equations (typeset) and the live numbers of the current run. **Compute everything** fills every page; **Export full report (HTML)** writes the whole hub as one self-contained web page.
3b. Or press **Run quick demo** (about a minute): it sizes a 10 kN nozzle, computes the heat load, a valve pulse, a test-fire and an altitude sweep, and opens a saved plume. Every tab has a **? How to read this tab** button and a plain-language "what it means" text box; inputs have tooltips and reject out-of-range values.
4. **Export all figures and tables...** (Start tab) writes every figure (PNG), the nozzle table and test-fire time series (CSV) and a text summary to a folder for the report.
5. The Engine tab re-sizes the nozzle automatically when you change a value (or pick an example engine). Cooling tab: **Compute heat load**, then **Size cooling**.
6. Plume tab: set the ambient pressure (or pick an altitude preset), choose a resolution (Draft is about a minute), press **Run plume simulation**.
   Switch the field (Mach, schlieren, pressure, temperature, **mesh**). **Load saved case** opens the precomputed runs in `results/`.
7. Start-up tab: press **Compute pulse** for the thrust, impulse and timing metrics, then **Run CFD start/stop window** to watch the
   start-up or shutdown inside the nozzle and plume, or **Make start-up video (MP4, live data)** for a digital-twin video (about 15 minutes; `test_video.m` is a scripted example).
8. Test stand tab: set c* efficiency, O/F and injector pressure drop, press **Run test fire**. It shows thrust (lbf),
   c* efficiency (%), Isp (s), O/F, mass flow (lb/s), total impulse (lbf-s) and chamber pressure (psi), with thrust and
   pressure traces (chamber, fuel manifold, oxidizer manifold) against time.
9. Altitude tab: thrust, Isp and diamond length against altitude (standard atmosphere, fixed nozzle).
10. Optional STAR-CCM+ tab: load a STAR-CCM+ centreline CSV and overlay it on the solver.

The solver is inviscid; near-wall (boundary-layer) refinement needs a viscous, body-fitted solver such as STAR-CCM+ and is outside this tool.

To reproduce every number of the nozzle / plume portion run `run_submission` (about 45 minutes; it runs `xcheck`, `run_nozzle_cases`, `analyze_cases`, `throat_study` and a programmatic self-test of the app, then collects the outputs in `results/`). `shocklab('selftest')` alone drives every tab in a few minutes.

## Layout

| Path | Purpose |
|---|---|
| `shocklab.m` | the interactive app, including the Results hub |
| `shocklab_icon.png` | window icon |
| `startup_video.m`, `test_video.m` | start-up MP4 with live data tracking (app button and scripted example) |
| `+jet/hub_text.m`, `+jet/tex_image.m` | text, theory and equations of the hub pages; LaTeX typesetter used by the hub |
| `test_hub_tex.m` | typesets every hub formula (must print `0 failed`) |
| `+jet/gas_library.m` | generic perfect-gas models (air, N2, CO2, H2, He and generic hot propellant products) |
| `+jet/isentropic.m` | isentropic relations, area-Mach inversion, thrust coefficient |
| `+jet/size_nozzle.m` | nozzle sizer (optimal expansion or given area ratio, conical or bell contour) |
| `+jet/nozzle_heat.m`, `size_cooling.m` | Bartz heat transfer, wall conduction, regenerative coolant energy balance |
| `+jet/pulse_response.m` | valve pulse: chamber filling/emptying, thrust, impulse, timing metrics |
| `+jet/nozzle_solve.m` | 2-D axisymmetric Euler solver, nozzle interior plus plume, far-field stretched grid |
| `+jet/plume_solve.m` | plume-only solver (regression-tested against an independent Python implementation) |
| `+jet/analyze_shocks.m`, `reference_jet.m` | shock diagnostics and textbook predictions |
| `+jet/field_panel.m`, `render_nozzle.m`, `render_schlieren.m` | plotting with nozzle geometry |
| `xcheck.m`, `xcheck_py.csv` | solver regression check (must print `XCHECK PASS`) |
| `run_submission.m` | one-command reproduction of the portion's results |
| `run_nozzle_cases.m`, `analyze_cases.m`, `throat_study.m`, `offset_study.m`, `refine_study.m`, `cd_study.m` | production CFD cases, shock analysis, resolution, wall-offset, interior-refinement and throat-curvature studies |
| `run_studies.m`, `run_hires.m`, `demo_sizer.m`, `demo_pulse.m` | sizer, cooling, ambient sweep, ascent and pulse studies |

## Model summary

Gas: calorically perfect, properties chosen per gas. Nozzle: isentropic stagnation relations, choked throat,
thrust F = mdot ue + (pe - pa) Ae, divergence loss for conical nozzles. Heat: Bartz correlation for the hot-gas coefficient,
adiabatic wall temperature with recovery factor Pr^(1/3), one-dimensional wall conduction, Dittus-Boelter coolant side,
counterflow regenerative energy balance. Flow solver: finite volume, MUSCL (van Albada limiter) with HLLC fluxes, SSP-RK2, axisymmetric source term,
immersed ghost-cell wall, localized mesh refinement in the nozzle interior (fine cells from the inlet to 0.6 exit radii, geometric transition to the plume grid), subsonic stagnation inlet, stretched grid and sponge layers toward the far field.

## Accuracy and limitations (read before quoting numbers)

* **Inviscid.** The flow solver is Euler: no boundary layer and no turbulent mixing, so the slip layer rolls up into vortices
  and shock cells persist longer than in a real plume.
* **Wall.** The nozzle wall is an immersed staircase. Faces between fluid and solid cells carry pressure only, so mass is conserved
  between inlet, throat and exit (checked in every run, typically within 1 %). The wall also reduces the discharge coefficient:
  the CFD mass flow is about 8 to 11 % below the sizer's ideal value, almost independent of resolution (`throat_study.m`), so CFD
  thrust is correspondingly lower than the analytic thrust. The exit Mach number, pressure ratio and shock pattern follow the area
  ratio and are not affected. The sizer's analytic numbers remain the design values.
* **Resolution and refinement.** The plume uses `nres` cells per exit radius; the nozzle interior is refined separately with
  `nres_in`, snapped so the throat radius is a whole number of cells. Presets: Draft (12/27), Standard (16/32), Fine (24/40).
  `refine_study.m`: interior 12 cells gives discharge coefficient 0.82 (thrust -26 %), 27 gives 0.92 (-13 %), 39 gives 0.91,
  50 gives 0.94 (-10 %), so under-resolved interiors are strongly penalized and 27 to 32 is the cost-effective choice.
* **Shock-cell spacing** is measured between axis Mach maxima and compared with the Prandtl-Pack estimate, which is only good to
  about 15 to 25 % for real exits with a divergent bell. The Mach disk detector reports NaN unless a sharp axis normal shock of finite width (subsonic patch at least 0.2 R_e wide) exists; thin axis filaments, a numerical artifact of axisymmetric Euler solvers, are rejected.
* **Ambient gas** uses the same gamma and gas constant as the exhaust (no species tracking).
* **Heat transfer** is quasi-steady Bartz with generic coolant properties.

## Hosting

The app is a MATLAB program. For the requirement of a shareable link, put this folder in a GitHub repository and share the
repository link. No passwords, API keys or tokens are used anywhere in the code; `.gitignore` keeps large temporary files out.

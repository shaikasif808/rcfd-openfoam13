gyroidTPnS_UCS10mm_70p_Re473_extendedOutlet: steady flow in OpenFOAM-13 and rCFD preparation stage
===================================================================================================

Mesh: 96 575 475 cells (constant/polyMesh of the v2406 case, read only), patches inletPipe,
outletPipe, latticeStructure. 128 processes on 4 nodes of 32.

Two jobs, both submitted IN THE CASE FOLDER (the scripts have no --chdir line):

    cd <case folder>
    sbatch job1_flow.sbatch          steady flow, continues when submitted again
    sbatch job2_rcfd.sbatch          rCFD database in ./data (needs rcfd_foam2 r8)

New files (nothing of the v2406 case is overwritten)
----------------------------------------------------
  0.of13/U p k omega nut         fields and boundary conditions in OpenFOAM-13 syntax
  constant/physicalProperties    nu = 1e-06 m2/s          (was transportProperties)
  constant/momentumTransport     RAS, kOmegaSST           (was turbulenceProperties)
  system.flow/                   controlDict, fvSchemes_1, fvSchemes_2, fvSolution, decomposeParDict
  system.record/                 controlDict, functions (rCFDPrep), fvSchemes, fvSolution
  rCFD/rCFD_user_prep.h          frame interval 0.01 s, two frames, one phase, density 1000 kg/m3
                                 (the copy of the fischerK header is kept as rCFD_user_prep.h.fischerK)
  job1_flow.sbatch, job2_rcfd.sbatch, README_rcfd.txt

What the jobs change in the folder
----------------------------------
  0, system          renamed once to 0.v2406 and system.v2406; 0 becomes a copy of 0.of13,
                     system a copy of system.flow (job 1) or system.record (job 2), renewed at
                     every job start. Change settings in system.flow/ and system.record/.
  processor0..127    decomposed mesh and flow states (job 1); processor*/0 becomes a copy of the
                     last flow state (job 2)
  data/              the rCFD database (job 2). Never removed by the scripts.
  log.*, postProcessing/
  constant/polyMesh, 0.orig, Allrun.bash, triSurface: not touched.

Job 1: steady flow
------------------
Same model and values as the v2406 case: water, mean inlet velocity 0.012447 m/s (Re 473),
fixedMean at inletPipe, zeroGradient velocity and p = 0 at outletPipe, noSlip walls, kOmegaSST with
k = 9.45e-06 and omega = 2.96e-03 at the inlet, wall functions, relaxation 0.3 / 0.7 / 0.4,
residual limits p 1e-05 and U 1e-07, at most 20000 iterations, first-order convection for 200
iterations and second-order after that. Start field from potentialFoam, as in Allrun.bash.

Different from the v2406 case (see the comment in system.flow/fvSchemes_2): after the switch at
iteration 200 the gradient of U is cellLimited (was leastSquares), the Laplacian and the
surface-normal gradient are limited 0.5 (was corrected) and k and omega use limitedLinear (was
QUICK). With the original three entries the run diverged in OpenFOAM-13 within 20 iterations
after the switch, with and without the turbulence model, on the test mesh described below.

Steps of the job: decomposePar (serial, one to two hours for this mesh), checkMesh,
potentialFoam, foamRun. Done steps are skipped. 20 minutes before the time limit (2 days) the job
writes the flow and stops; submit it again and it continues. The job prints which older flow
states can be removed (about 8 GB each). No renumberMesh: in OpenFOAM-13 it removes
cellProcAddressing of the processor meshes, which the recording needs, and it did not shorten the
iterations on the test mesh.

Watch in log.slurm.flow.<job>: residuals of the last iteration, mean p/rho at the inlet patch and
on the planes z = 0 and z = 0.1 m, largest velocity. The job ends with "solution converged" in
log.foamRun.flow* when both residual limits are reached.

Turbulence model: with these inlet values k/omega is 3200 times the viscosity of water. On the
test mesh the turbulent viscosity is 1.7 times the molecular one on average between the inlet and
the first two unit cells (up to 270 times near the inlet) and below 0.02 times further downstream:
the model changes the flow in the inlet pipe and leaves the flow in the lattice laminar. For a
laminar run set   simulationType laminar;   in constant/momentumTransport before job 1 (k, omega
and nut are then not used).

Job 2: rCFD preparation stage
-----------------------------
The last flow state is copied to time 0. foamRun then runs with "solver functions": no flow is
solved, the function object rCFDPrep transports three position labels with the frozen flux for
0.03 s (time step 0.5 ms) and writes two frames of 0.01 s to ./data.

Job 2 stops if log.foamRun.flow* has no "solution converged". If the pressure values of job 1 no
longer change and you want to record that flow:

    sbatch --export=ALL,UNCONVERGED=1 job2_rcfd.sbatch

Frame interval: set in three places: global_time_step in rCFD/rCFD_user_prep.h, recordStart in
system.record/functions, and deltaT in system.record/controlDict must divide it (endTime = three
frame intervals + 0.0001).

Lines to look for in log.slurm.rcfd.<job>
  rCFD prep: origin of the cells ...     where the origin of each cell was found, and the time
  frame 1/2, frame 2/2                   shifts per frame, displacement, times
  peak resident memory per rank
  database complete

Why package r8
--------------
Up to r7 every process held three arrays over the whole mesh (80 bytes per cell of the mesh: 7.7 GB
per process here), searched the origin of a cell, if it was not among its neighbours, in a loop
over all cells of the process, and held the list of all origins handed to the other processes
(96 bytes per entry; about a fifth of the cells and more). r8 checks the mesh in blocks of one
million cells, finds the nearest cell through a grid of bins and hands the origins over in rounds
of four million. The databases are the same file by file as with r7.

Tested, and not tested
----------------------
Tested in the workspace on a coarse mesh of the same surface file (683 429 cells, same three
patches, wall layers, 4 processes), in a folder laid out like this case: job 1 from the v2406
layout (renames, decomposition, potentialFoam, flow across the scheme switch, stop by the
time-limit signal, restart), job 2 (refusal without convergence, UNCONVERGED=1, recording,
complete database). Largest velocity 0.058 m/s, p/rho 0.0120 m2/s2 at the inlet on that mesh.
Not tested: the 96.6 million cell mesh, 128 processes, scotch (the workspace build has none),
the SLURM lines.

Estimates for this mesh, scaled from the test mesh with the number of cells
  processor meshes 14 GB, one flow state 8 GB, database 45 GB (data/topo 36 GB of text)
  flow: 5 to 15 s per iteration on 128 cores. On the test mesh the residual of U was 3e-06
        after 490 iterations (limit 1e-07): expect several thousand iterations here
  recording: about 2 GB per process, expected well below one hour (30 s on the test mesh)

Not part of this set
--------------------
rCFD/rCFD_user_run.h is still the header of the fischerK case (patches inlet, outlet,
reactingWall). The preparation stage does not use it. It has to be adapted to inletPipe,
outletPipe and latticeStructure before an rCFD run; the run program also still reads the
topology of the database as text (about 36 GB here), which has not been tried at this size.

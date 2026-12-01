# Protein-Ligand MD Simulation, MMPBSA & MMGBSA with GROMACS

> Summarized from: _Simulasi Molecular Dynamics Protein-Ligand, Perhitungan MMPBSA dan MMGBSA menggunakan GROMACS_ [Protein-Ligand Molecular Dynamics Simulation and MMPBSA/MMGBSA Calculation Using GROMACS] (Purnawan Pontana Putra & Junaidin, INBIO 2022). Example case: protein **3HTB**, with the ligand code standardized to **LIG**.

> ⚠️ **Important before you start:** all parameter files, file names, and commands in this tutorial use the ligand code **`LIG`** (all uppercase). First rename the original ligand residue code (the 3-letter code on the `HETATM` lines) in your complex/ligand file to `LIG`, following the steps in **Section 3**. If the code is not renamed, the group name `Protein_LIG` in the `.mdp` files and the index file will not match, and `grompp` will fail.

---

## 1. Software Installation

### 1.1 CUDA (optional, for GPU use)

```bash
wget https://developer.download.nvidia.com/compute/cuda/repos/ubuntu2004/x86_64/cuda-ubuntu2004.pin
sudo mv cuda-ubuntu2004.pin /etc/apt/preferences.d/cuda-repository-pin-600
wget https://developer.download.nvidia.com/compute/cuda/11.6.1/local_installers/cuda-repo-ubuntu2004-11-6-local_11.6.1-510.47.03-1_amd64.deb
sudo dpkg -i cuda-repo-ubuntu2004-11-6-local_11.6.1-510.47.03-1_amd64.deb
sudo apt-key add /var/cuda-repo-ubuntu2004-11-6-local/7fa2af80.pub
sudo apt-get update
sudo apt-get -y install cuda
nvidia-smi   # check installation
```

### 1.2 GROMACS

```bash
tar xfz gromacs-2026.3.tar.gz
cd gromacs-2026.3
mkdir build 
cd build
cmake .. -DGMX_BUILD_OWN_FFTW=ON -DREGRESSIONTEST_DOWNLOAD=ON
cmake .. -DGMX_GPU=CUDA
make
make check
sudo make install
source /usr/local/gromacs/bin/GMXRC

# Add to PATH (nano ~/.bashrc):
export PATH=$PATH:/usr/local/gromacs/bin

gmx   # check installation
```

### 1.3 Conda

```bash
bash Miniconda3-latest-Linux-x86_64.sh
# Add to ~/.bashrc:
export PATH=$PATH:/home/<user>/miniconda3/bin
conda   # check installation
```

### 1.4 ACPYPE

```bash
conda install -c conda-forge acpype
conda activate
acpype   # check installation
```

### 1.5 gmx_MMPBSA

```bash
sudo apt install git
conda update conda
conda create -n gmxMMPBSA python=3.9 -y -q
conda activate gmxMMPBSA
conda install -c conda-forge mpi4py=3.1.3 ambertools=21.12 compilers -y -q
python -m pip install git+https://github.com/Valdes-Tresanco-MS/ParmEd.git@v3.4
python -m pip install pyqt5
python -m pip install gmx_MMPBSA

# update:
python -m pip install gmx_MMPBSA -U

conda activate gmxMMPBSA
gmx_MMPBSA -h   # check installation
```

### 1.6 Grace, Chimera, VMD

```bash
# Grace
sudo apt-get update
sudo apt-get install grace

# Chimera (download first from cgl.ucsf.edu)
chmod +x chimera-alpha-linux_x86_64.bin
./chimera-alpha-linux_x86_64.bin

# VMD (download first, then extract)
tar -zxvf vmd-1.9.4a55.bin.LINUXAMD64-CUDA102-OptiX650-OSPRay185-RTXRTRT.opengl.tar.gz
sudo su
./configure
cd src
make install
# add the bin folder containing the vmd executable to PATH
```

---

## 2. Required Parameter Files (.mdp)

Prepare 5 files in the working folder: `ions.mdp`, `em.mdp`, `nvt.mdp`, `npt.mdp`, `md.mdp`. The full content of each file follows the standard Lemkul protocol (cutoff parameters, PME, V-rescale thermostat, Berendsen/Parrinello-Rahman barostat). Key points that **must be adjusted manually**:

|File|What to change|
|---|---|
|`nvt.mdp` / `npt.mdp` / `md.mdp`|`tc-grps = Protein_LIG Water_and_ions` (already filled in; valid once the ligand code has been renamed to `LIG`)|
|`md.mdp`|`nsteps` according to simulation length (see the **ns → nsteps conversion table** below)|
|`md.mdp` / `nvt.mdp` / `npt.mdp`|`ref_t` = target temperature (default 300 K)|

### ⏱️ Converting Simulation Length (ns) → `nsteps` in `md.mdp`

GROMACS does not read simulation length in ns but as a **number of steps (`nsteps`)**. Calculate it before editing `md.mdp`.

**Formula:**

```
nsteps = (simulation length in ns × 1000) / dt
```

- `× 1000` → converts ns to ps (1 ns = 1000 ps)
- `dt` → time step in ps (in this tutorial `dt = 0.002` ps = 2 fs)

So, with `dt = 0.002`: **`nsteps = simulation length (ns) × 500000`**

**Example:** for a 50 ns simulation → 50 × 1000 = 50,000 ps → 50,000 / 0.002 = **25,000,000** → write `nsteps = 25000000`

**Quick reference (dt = 0.002 ps):**

|Simulation length|In ps|`nsteps`|Frames in `md.xtc`*|
|---|---|---|---|
|1 ns|1,000 ps|`500000`|101|
|10 ns|10,000 ps|`5000000`|1,001|
|20 ns|20,000 ps|`10000000`|2,001|
|50 ns|50,000 ps|`25000000`|5,001|
|100 ns|100,000 ps|`50000000`|10,001|
|200 ns|200,000 ps|`100000000`|20,001|

*Number of frames = (simulation length in ps / 10 ps) + 1, because `nstxout-compressed = 5000` → 5000 × 0.002 = 10 ps per frame. This number matters when choosing `startframe`/`endframe` for MMGBSA/MMPBSA (**Section 12**).

> ⚠️ **Note:**
> 
> - If `dt` is changed (e.g. to `0.004` with *hydrogen mass repartitioning*), `nsteps` **must be recalculated**: `nsteps = (ns × 1000) / 0.004`.
> - Write `nsteps` **without thousands separators** (e.g. `25000000`, not `25,000,000`).
> - Also update the comment on the `nsteps` line so it is not confusing when re-read later.

### ions.mdp

```ini
; LINES STARTING WITH ';' ARE COMMENTS
title                   = Minimization                ; Title of run

; Parameters describing what to do, when to stop and what to save
integrator              = steep                        ; Algorithm (steep = steepest descent minimization)
emtol                   = 1000.0                        ; Stop minimization when the maximum force < 10.0 kJ/mol
emstep                  = 0.01                          ; Energy step size
nsteps                  = 50000                         ; Maximum number of (minimization) steps to perform

; Parameters describing how to find the neighbors of each atom and how to calculate the interactions
nstlist                 = 1                             ; Frequency to update the neighbor list and long range forces
cutoff-scheme           = Verlet
ns_type                 = grid                          ; Method to determine neighbor list (simple, grid)
rlist                   = 1.0                           ; Cut-off for making neighbor list (short range forces)
coulombtype             = cutoff                        ; Treatment of long range electrostatic interactions
rcoulomb                = 1.0                           ; long range electrostatic cut-off
rvdw                    = 1.0                           ; long range Van der Waals cut-off
pbc                     = xyz                           ; Periodic Boundary Conditions
```

### em.mdp

```ini
; LINES STARTING WITH ';' ARE COMMENTS
title                   = Minimization                ; Title of run

; Parameters describing what to do, when to stop and what to save
integrator              = steep                        ; Algorithm (steep = steepest descent minimization)
emtol                   = 1000.0                        ; Stop minimization when the maximum force < 10.0 kJ/mol
emstep                  = 0.01                          ; Energy step size
nsteps                  = 50000                         ; Maximum number of (minimization) steps to perform

; Parameters describing how to find the neighbors of each atom and how to calculate the interactions
nstlist                 = 1                             ; Frequency to update the neighbor list and long range forces
cutoff-scheme           = Verlet
ns_type                 = grid                          ; Method to determine neighbor list (simple, grid)
rlist                   = 1.2                           ; Cut-off for making neighbor list (short range forces)
coulombtype             = PME                           ; Treatment of long range electrostatic interactions
rcoulomb                = 1.2                           ; long range electrostatic cut-off
vdwtype                 = cutoff
vdw-modifier            = force-switch
rvdw-switch             = 1.0
rvdw                    = 1.2                           ; long range Van der Waals cut-off
pbc                     = xyz                           ; Periodic Boundary Conditions
DispCorr                = no
```

### nvt.mdp

```ini
title                   = Protein-ligand complex NVT equilibration
define                  = -DPOSRES                      ; position restrain the protein and ligand

; Run parameters
integrator              = md                            ; leap-frog
nsteps                  = 50000                         ; 2 * 50000 = 100 ps
dt                      = 0.002                         ; 2 fs

; Output control
nstenergy               = 500                           ; save energies every 1.0 ps
nstlog                  = 500                           ; update log file every 1.0 ps
nstxout-compressed      = 500                           ; save coordinates every 1.0 ps

; Bond parameters
continuation            = no                            ; first dynamics run
constraint_algorithm    = lincs                         ; holonomic constraints
constraints             = h-bonds                       ; bonds to H are constrained
lincs_iter              = 1                             ; accuracy of LINCS
lincs_order             = 4                             ; also related to accuracy

; Neighbor searching and vdW
cutoff-scheme           = Verlet
ns_type                 = grid                          ; search neighboring grid
nstlist                 = 20                            ; largely irrelevant with Verlet
rlist                   = 1.2
vdwtype                 = cutoff
vdw-modifier            = force-switch
rvdw-switch             = 1.0
rvdw                    = 1.2                           ; short-range van der Waals cutoff (in nm)

; Electrostatics
coulombtype             = PME                           ; Particle Mesh Ewald for long-range electrostatics
rcoulomb                = 1.2                           ; short-range electrostatic cutoff (in nm)
pme_order               = 4                             ; cubic interpolation
fourierspacing          = 0.16                          ; grid spacing for FFT

; Temperature coupling
tcoupl                  = V-rescale                     ; modified Berendsen thermostat
tc-grps                 = Protein_LIG  Water_and_ions   ; two coupling groups - more accurate  <-- ligand code must be LIG
tau_t                   = 0.1     0.1                   ; time constant, in ps
ref_t                   = 300     300                   ; reference temperature, one for each group, in K

; Pressure coupling
pcoupl                  = no                            ; no pressure coupling in NVT

; Periodic boundary conditions
pbc                     = xyz                           ; 3-D PBC

; Dispersion correction is not used for proteins with the C36 additive
DispCorr                = no

; Velocity generation
gen_vel                 = yes                           ; assign velocities from Maxwell distribution
gen_temp                = 300                           ; temperature for Maxwell distribution
gen_seed                = -1                            ; generate a random seed
```

### npt.mdp

```ini
title                   = Protein-ligand complex NPT equilibration
define                  = -DPOSRES                      ; position restrain the protein and ligand

; Run parameters
integrator              = md                            ; leap-frog integrator
nsteps                  = 50000                         ; 2 * 50000 = 100 ps
dt                      = 0.002                         ; 2 fs

; Output control
nstenergy               = 500                           ; save energies every 1.0 ps
nstlog                  = 500                           ; update log file every 1.0 ps
nstxout-compressed      = 500                           ; save coordinates every 1.0 ps

; Bond parameters
continuation            = yes                           ; continuing from NVT
constraint_algorithm    = lincs                         ; holonomic constraints
constraints             = h-bonds                       ; bonds to H are constrained
lincs_iter              = 1                             ; accuracy of LINCS
lincs_order             = 4                             ; also related to accuracy

; Neighbor searching and vdW
cutoff-scheme           = Verlet
ns_type                 = grid                          ; search neighboring grid
nstlist                 = 20                            ; largely irrelevant with Verlet
rlist                   = 1.2
vdwtype                 = cutoff
vdw-modifier            = force-switch
rvdw-switch             = 1.0
rvdw                    = 1.2                           ; short-range van der Waals cutoff (in nm)

; Electrostatics
coulombtype             = PME                           ; Particle Mesh Ewald for long-range electrostatics
rcoulomb                = 1.2
pme_order               = 4                             ; cubic interpolation
fourierspacing          = 0.16                          ; grid spacing for FFT

; Temperature coupling
tcoupl                  = V-rescale                     ; modified Berendsen thermostat
tc-grps                 = Protein_LIG  Water_and_ions   ; two coupling groups - more accurate  <-- ligand code must be LIG
tau_t                   = 0.1     0.1                   ; time constant, in ps
ref_t                   = 300     300                   ; reference temperature, one for each group, in K

; Pressure coupling
pcoupl                  = Berendsen                     ; pressure coupling is on for NPT
pcoupltype              = isotropic                     ; uniform scaling of box vectors
tau_p                   = 2.0                           ; time constant, in ps
ref_p                   = 1.0                           ; reference pressure, in bar
compressibility         = 4.5e-5                        ; isothermal compressibility of water, bar^-1
refcoord_scaling        = com

; Periodic boundary conditions
pbc                     = xyz                           ; 3-D PBC

; Dispersion correction is not used for proteins with the C36 additive
DispCorr                = no

; Velocity generation
gen_vel                 = no                            ; velocity generation off after NVT
```

### md.mdp

```ini
title                   = Protein-ligand complex MD simulation

; ============================================================
; SIMULATION LENGTH -> nsteps CONVERSION
; nsteps = (simulation length [ns] x 1000) / dt [ps]
; with dt = 0.002 ps  ->  nsteps = simulation length [ns] x 500000
;   1 ns   = 500000       |   50 ns  = 25000000
;   10 ns  = 5000000      |   100 ns = 50000000
;   20 ns  = 10000000     |   200 ns = 100000000
; ============================================================

; Run parameters
integrator              = md                            ; leap-frog integrator
nsteps                  = 500000                        ; 500000 x 0.002 ps = 1000 ps = 1 ns  <-- CHANGE TO MATCH SIMULATION LENGTH (see table above)
dt                      = 0.002                         ; 2 fs  <-- if changed, recalculate nsteps

; Output control
nstenergy               = 5000                          ; save energies every 10.0 ps
nstlog                  = 5000                          ; update log file every 10.0 ps
nstxout-compressed      = 5000                          ; save coordinates every 10.0 ps

; Bond parameters
continuation            = yes                           ; continuing from NPT
constraint_algorithm    = lincs                         ; holonomic constraints
constraints             = h-bonds                       ; bonds to H are constrained
lincs_iter              = 1                             ; accuracy of LINCS
lincs_order             = 4                             ; also related to accuracy

; Neighbor searching and vdW
cutoff-scheme           = Verlet
ns_type                 = grid                          ; search neighboring grid
nstlist                 = 20                            ; largely irrelevant with Verlet
rlist                   = 1.2
vdwtype                 = cutoff
vdw-modifier            = force-switch
rvdw-switch             = 1.0
rvdw                    = 1.2                           ; short-range van der Waals cutoff (in nm)

; Electrostatics
coulombtype             = PME                           ; Particle Mesh Ewald for long-range electrostatics
rcoulomb                = 1.2
pme_order               = 4                             ; cubic interpolation
fourierspacing          = 0.16                          ; grid spacing for FFT

; Temperature coupling
tcoupl                  = V-rescale                     ; modified Berendsen thermostat
tc-grps                 = Protein_LIG  Water_and_ions   ; two coupling groups - more accurate  <-- ligand code must be LIG
tau_t                   = 0.1     0.1                   ; time constant, in ps
ref_t                   = 300     300                   ; reference temperature, one for each group, in K  <-- CHANGE TEMPERATURE IF NEEDED

; Pressure coupling
pcoupl                  = Parrinello-Rahman             ; pressure coupling is on for NPT
pcoupltype              = isotropic                     ; uniform scaling of box vectors
tau_p                   = 2.0                           ; time constant, in ps
ref_p                   = 1.0                           ; reference pressure, in bar
compressibility         = 4.5e-5                        ; isothermal compressibility of water, bar^-1

; Periodic boundary conditions
pbc                     = xyz                           ; 3-D PBC

; Dispersion correction is not used for proteins with the C36 additive
DispCorr                = no

; Velocity generation
gen_vel                 = no                            ; continuing from NPT equilibration
```
---

## 3. Ligand & Protein Preparation

### 3.1 Rename the ligand code to `LIG` (required)

Open the complex file (e.g. `3htb.pdb`) in a text editor. Find the ligand's `HETATM` lines and note its residue code (3 letters, columns 18–20). Replace that code with `LIG`, or use the following command:

```bash
# Replace <CODE> with the original 3-letter ligand code on the HETATM lines
sed -i 's/<CODE>/LIG/g' 3htb.pdb

# Check the result: every ligand line should now read LIG
grep LIG 3htb.pdb
```

> The original code and `LIG` are both 3 letters, so the PDB column positions do not shift. If the ligand comes from a separate file (e.g. a docking output), rename the code in that ligand file the same way.

### 3.2 Separate protein & ligand

```bash
grep ATOM 3htb.pdb > Protein.pdb
grep LIG  3htb.pdb > LIG.pdb
```

Add H atoms to `LIG.pdb` using **UCSF Chimera**: `Tools > Structure Editing > AddH` → `File > Save PDB` (overwrite `LIG.pdb`).

---

## 4. Topology Setup

### 4.1 Receptor (Protein) Topology

```bash
gmx pdb2gmx -f Protein.pdb -ignh
# Select force field  : 5  (AMBER99SB)
# Select water model  : 1  (TIP3P)
```

Output: `topol.top`, `posre.itp`, `conf.gro`

### 4.2 Ligand Topology

```bash
conda activate
acpype -i LIG.pdb
```

The output is in the `LIG.acpype/` folder. Move **`LIG_NEW.pdb`** and **`LIG_GMX.itp`** to the working folder. Check that the molecule name under `[ moleculetype ]` in `LIG_GMX.itp` is `LIG`, then:

```bash
gmx editconf -f LIG_NEW.pdb -o LIG_fix.gro
```

### 4.3 Merging the Topologies (manually, with a text editor)

1. **conf.gro**: copy the ligand coordinate lines from `LIG_fix.gro` to the bottom of `conf.gro` (before the last box vector line). Update the total atom count on line 2 (`total_protein + total_ligand`).
2. **topol.top**: add `#include "LIG_GMX.itp"` directly below `#include "amber99sb.ff/forcefield.itp"`.
3. In the `[ molecules ]` section at the bottom of `topol.top`, add:
    
    ```
    LIG    1
    ```
    

---

## 5. Solvation & Ions

```bash
# Create the simulation box (dodecahedron, 1.0 nm distance)
gmx editconf -f conf.gro -o newbox.gro -bt dodecahedron -d 1.0

# Add solvent (water)
gmx solvate -cp newbox.gro -cs spc216.gro -p topol.top -o solv.gro

# Prepare the system for adding ions
gmx grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr

# Neutralize the system with NaCl
gmx genion -s ions.tpr -o solv_ions.gro -p topol.top -pname NA -nname CL -neutral
# Select group: 15 (SOL)
```

---

## 6. Energy Minimization

```bash
gmx grompp -f em.mdp -c solv_ions.gro -p topol.top -o em.tpr
gmx mdrun -v -deffnm em
```

Check the result (`Potential Energy` should be negative & stable):

```bash
gmx energy -f em.edr -o minimenergi.xvg   # select: 11 0 (Potential)
xmgrace minimenergi.xvg
```

---

## 7. Equilibration (NVT → NPT)

### 7.1 Ligand position restraints

```bash
gmx genrestr -f LIG_fix.gro -o posre_LIG.itp   # select group: 2 (LIG)
```

Add to `topol.top`:

```
; Ligand position restraints
#ifdef POSRES
#include "posre_LIG.itp"
#endif
```

### 7.2 Index file (combine Protein + Ligand)

```bash
gmx make_ndx -f em.gro -o index.ndx
# type: 1 | 13   (Protein | LIG)  → then q
```

> Number `13` is the `LIG` group in this example. Check the number in the group list that appears, as it may differ between systems. The result is a new group named **`Protein_LIG`**, exactly matching `tc-grps` in the `.mdp` files.

### 7.3 NVT (temperature equilibration)

> Make sure `tc-grps` in `nvt.mdp` is set to `Protein_LIG Water_and_ions`

```bash
gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -n index.ndx -o nvt.tpr
gmx mdrun -v -deffnm nvt &
tail -f nvt.log   # monitor progress
```

### 7.4 NPT (pressure equilibration)

> Make sure `tc-grps` in `npt.mdp` is set accordingly as well

```bash
gmx grompp -f npt.mdp -c nvt.gro -t nvt.cpt -r nvt.gro -p topol.top -n index.ndx -o npt.tpr
gmx mdrun -v -s npt.tpr -deffnm npt &
tail -f npt.log
```

---

## 8. Production MD Simulation

> Edit `md.mdp`: calculate `nsteps` from the simulation length (ns) using the **conversion table in Section 2**. `tc-grps` is already `Protein_LIG`.

```bash
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -n index.ndx -o md.tpr
gmx mdrun -v -s md.tpr -deffnm md &
```

> Long simulations can be paused and resumed. See **Section 14 (Pause & Resume)**.

---

## 9. Trajectory Extraction & Preparation

```bash
# Center the protein in the box, remove PBC
gmx trjconv -s md.tpr -f md.xtc -o md_center.xtc -center -pbc mol -ur compact
# select: 1 (center) → 0 (output)

# Extract a single frame (e.g. t = 0 ns)
gmx trjconv -s md.tpr -f md_center.xtc -o start.pdb -dump 0

# Fit rotation+translation for smooth visualization
gmx trjconv -s md.tpr -f md.xtc -o md.xtc -fit rot+trans
# select: 4 (Backbone) → 0 (System)
```

---

## 10. Result Analysis (visualize all with `xmgrace <file>.xvg`)

|Analysis|Command|
|---|---|
|Minimization energy|`gmx energy -f em.edr -o minimenergi.xvg` → select `11 0` (Potential)|
|Temperature (NVT)|`gmx energy -f nvt.edr -o temp.xvg` → select `16 0` (Temperature)|
|Pressure (NPT)|`gmx energy -f npt.edr -o pressure.xvg` → select `18 0` (Pressure)|
|Prepare analysis trajectory|`gmx trjconv -s md.tpr -f md.xtc -o analisis.xtc -pbc mol -ur compact` → select `0`|
|RMSD (Backbone)|`gmx rms -s md.tpr -f analisis.xtc -o rmsd.xvg -tu ns` → select `4` then `4`|
|RMSD Protein-Ligand|`gmx rms -s md.tpr -f analisis.xtc -o rmsd_pro_LIG.xvg -tu ns` → select `1` then `13`|
|RMSF per atom|`gmx rmsf -s md.tpr -f analisis.xtc -o rmsf_atom.xvg` → select `4`|
|RMSF per residue|`gmx rmsf -s md.tpr -f analisis.xtc -res -o rmsf_rec.xvg` → select `3` (C-alpha)|
|Radius of Gyration|`gmx gyrate -s md.tpr -f md.xtc -o gyration.xvg` → select `4`|
|SASA|`gmx sasa -s md.tpr -f md.xtc -o sasa.xvg` → select `4`|
|Hydrogen Bonds|`gmx hbond -s md.tpr -f md.xtc -num hbond.xvg` → select `1` then `13`|

---

## 11. Structure & Motion Visualization

### 11.1 Chimera (static structure)

```bash
gmx editconf -f md.gro -o MD_visual.pdb
```

`File > Open > MD_visual.pdb` → `Presets > Interactive 1 (Ribbons)` → `Presets > Publication 3`. Focus on the ligand: `Select > Residue > LIG` → `Actions > Focus` → `Actions > Color > Red`

### 11.2 VMD (molecular motion movie)

Create a `vmd.tcl` file containing the representation script (NewCartoon for the protein, Licorice for the ligand & residues within 8 Å, HBonds for hydrogen bonds). Run:

```bash
vmd md.gro md.xtc -e vmd.tcl
```

Click the ▶ button in VMD Main to play the animation.

---

## 12. MMGBSA & MMPBSA Calculation

### 12.1 Preparation

```bash
gmx editconf -f md.tpr -o md.pdb        # make sure the protein is inside the box
gmx make_ndx -n index.ndx               # select 1 | 13 → q

gmx trjconv -s md.tpr -f md.xtc -o md_noPBC.xtc -pbc mol -center -n -ur compact
# select: 0 (center) → 0 (output)

gmx trjconv -s md.tpr -f md_noPBC.xtc -o md_fit.xtc -n -fit rot+trans   # optional
# select: 0 → 0

conda activate gmxMMPBSA
```

Copy **`LIG_bcc_gaff2.mol2`** from the `LIG.acpype/` folder to the working folder.

### 12.2 MMGBSA

Create `mmpbsa.in`:

```ini
&general
sys_name="Prot-LIG-ST",
startframe=5,
endframe=14,
forcefields="oldff/leaprc.ff99SB,leaprc.gaff2"
/
&gb
igb=5, saltcon=0.150,
/
```

Run:

```bash
gmx_MMPBSA -O -i mmpbsa.in -cs md.tpr -ci index.ndx -cg 1 13 -ct md_noPBC.xtc -lm LIG_bcc_gaff2.mol2
```

Result: `FINAL_RESULTS_MMPBSA.dat` (**GENERALIZED BORN** section)

### 12.3 MMPBSA

Duplicate the working folder and change the content of `mmpbsa.in` to:

```ini
&general
startframe=5, endframe=15, interval=5,
forcefields="oldff/leaprc.ff99SB,leaprc.gaff2"
/
&pb
istrng=0.15, fillratio=4.0
/
```

Run the same command:

```bash
gmx_MMPBSA -O -i mmpbsa.in -cs md.tpr -ci index.ndx -cg 1 13 -ct md_noPBC.xtc -lm LIG_bcc_gaff2.mol2
```

Result: `FINAL_RESULTS_MMPBSA.dat` (**POISSON BOLTZMANN** section)

### 12.4 Visualizing MMPBSA/MMGBSA Results (GUI)

```bash
gmx_MMPBSA_ana
```

Open the Delta charts → GGAS, GSOLV, EGB/EPB, TOTAL, etc.

### 12.5 Key Terms in `FINAL_RESULTS_MMPBSA.dat`

|Term|Meaning|
|---|---|
|VDWAALS|van der Waals contribution (MM)|
|EEL|Electrostatic energy (MM)|
|EPB / EGB|Electrostatic contribution to solvation energy (PB/GB)|
|ESURF = ENPOLAR + EDISPER|Nonpolar contribution to solvation energy|
|GGAS|Gas-phase energy|
|GSOLV|Total solvation energy|
|ΔTOTAL|Final **binding free energy** (kcal/mol) — the more negative, the stronger the protein-ligand binding (entropy not included)|

---

## 13. Alternative: Input Preparation via CHARMM-GUI (without manual acpype)

1. Register & log in at **charmm-gui.org** (use an institutional email).
2. `Solution Builder` → enter the PDB ID (e.g. `3htb`) → `Next Step`.
3. Tick `Protein` & `Hetero` (ligand) → `Next Step`.
4. Select `Use Antechamber to generate CHARMM top & par files` → `the SDF file from RCSB` → `Next Step`.
5. Replace the default ion (KCl) → `Add Simple Ion Type` → select `NaCl`, delete the KCl row (click `-`) → `Calculate Solvent Composition` → `Next Step`.
6. System Size → `Next Step` (default).
7. Force Field: select **AMBER**, tick `Hydrogen mass repartitioning`, tick `GROMACS`, select `NPT Ensemble`, set `Temperature` → `Next Step`.
8. Download `download.tgz`, extract it → enter the `gromacs/` folder.
9. Edit the `.mdp` files as needed (`nsteps`, `ref_t`).

### Run the simulation (`gromacs/` folder)

```bash
# Minimization
gmx grompp -f step4.0_minimization.mdp -o step4.0_minimization.tpr -c step3_input.gro -r step3_input.gro -p topol.top -n index.ndx -maxwarn -1
gmx mdrun -v -deffnm step4.0_minimization

# Equilibration
gmx grompp -f step4.1_equilibration.mdp -o step4.1_equilibration.tpr -c step4.0_minimization.gro -r step3_input.gro -p topol.top -n index.ndx
gmx mdrun -v -deffnm step4.1_equilibration

# Production
gmx grompp -f step5_production.mdp -o step5_1.tpr -c step4.1_equilibration.gro -p topol.top -n index.ndx
gmx mdrun -v -deffnm step5_1
```

Analysis (RMSD, RMSF, Rg, SASA, H-bond) & visualization (Chimera/VMD) use the **same commands as Sections 10–11**; just replace `md.tpr`/`md.xtc` → `step5_1.tpr`/`step5_1.xtc`.

---

## 14. Pausing & Resuming the Production Run

> All file names in this section follow the output of **Section 8** (`-deffnm md`): `md.tpr`, `md.cpt`, `md.log`, `md.xtc`, `md.edr`, and `md.gro`. Run every command from the **same working folder** as the simulation.

### 14.1 ⏸️ Pause Run

Send an interrupt signal so the checkpoint is saved safely:

```bash
killall gmx
```

Verify that a new checkpoint was saved (check its timestamp):

```bash
ls -la md.cpt
```

> ⚠️ **Do not** use `kill -9`; it risks a corrupted checkpoint or losing progress since the last checkpoint.

### 14.2 ▶️ Resume Run

Continue from the last checkpoint with GPU offload enabled:

```bash
gmx mdrun -v -s md.tpr -deffnm md -cpi md.cpt -nb gpu -pme gpu -bonded gpu -ntmpi 1 -ntomp 15 -pin on
```

> - `-cpi md.cpt` makes the simulation continue from the last step (not from zero). New output is automatically appended to the same `md.xtc`, `md.edr`, and `md.log`.
> - `-ntomp 15` is the number of CPU threads. Adjust it to the number of cores on your machine.
> - Without a GPU, remove the `-nb gpu -pme gpu -bonded gpu` options.

### 14.3 📊 Monitoring (optional, open a separate terminal)

Check the GPU in real time:

```bash
watch -n 1 nvidia-smi
```

Check actual performance (ns/day) from the log:

```bash
grep -A 4 "Performance:" md.log
```

### 14.4 Bash Aliases (optional, to avoid retyping)

Add to `~/.bashrc`:

```bash
alias md-pause='killall gmx'
alias md-resume='gmx mdrun -v -s md.tpr -deffnm md -cpi md.cpt -nb gpu -pme gpu -bonded gpu -ntmpi 1 -ntomp 15 -pin on'
```

Activate:

```bash
source ~/.bashrc
```

Usage:

```bash
md-pause
md-resume
```

> Note: the `md-resume` alias only works correctly when the terminal is in the run's working folder (the `md.tpr` and `md.cpt` paths are relative). For the CHARMM-GUI workflow (**Section 13**), replace `md` with `step5_1`.

---

## Reference

Purnawan Pontana Putra & Junaidin. _Simulasi Molecular Dynamics Protein-Ligand, Perhitungan MMPBSA dan MMGBSA menggunakan GROMACS_. Future Science, INBIO Indonesia, 2022. ISBN 978-623-98383-3-1.

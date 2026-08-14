t# Simulasi MD Protein-Ligand, MMPBSA & MMGBSA dengan GROMACS

> Diringkas dari: _Simulasi Molecular Dynamics Protein-Ligand, Perhitungan MMPBSA dan MMGBSA menggunakan GROMACS_ (Purnawan Pontana Putra & Junaidin, INBIO 2022). Contoh kasus: protein **3HTB**, ligand **JZ4**.

---

## 1. Instalasi Perangkat Lunak

### 1.1 CUDA (opsional, jika pakai GPU)

```bash
wget https://developer.download.nvidia.com/compute/cuda/repos/ubuntu2004/x86_64/cuda-ubuntu2004.pin
sudo mv cuda-ubuntu2004.pin /etc/apt/preferences.d/cuda-repository-pin-600
wget https://developer.download.nvidia.com/compute/cuda/11.6.1/local_installers/cuda-repo-ubuntu2004-11-6-local_11.6.1-510.47.03-1_amd64.deb
sudo dpkg -i cuda-repo-ubuntu2004-11-6-local_11.6.1-510.47.03-1_amd64.deb
sudo apt-key add /var/cuda-repo-ubuntu2004-11-6-local/7fa2af80.pub
sudo apt-get update
sudo apt-get -y install cuda
nvidia-smi   # cek instalasi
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

# Tambahkan ke PATH (nano ~/.bashrc):
export PATH=$PATH:/usr/local/gromacs/bin

gmx   # cek instalasi
```

### 1.3 Conda

```bash
bash Miniconda3-latest-Linux-x86_64.sh
# Tambahkan ke ~/.bashrc:
export PATH=$PATH:/home/<user>/miniconda3/bin
conda   # cek instalasi
```

### 1.4 ACPYPE

```bash
conda install -c conda-forge acpype
conda activate
acpype   # cek instalasi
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
gmx_MMPBSA -h   # cek instalasi
```

### 1.6 Grace, Chimera, VMD

```bash
# Grace
sudo apt-get update
sudo apt-get install grace

# Chimera (download dulu dari cgl.ucsf.edu)
chmod +x chimera-alpha-linux_x86_64.bin
./chimera-alpha-linux_x86_64.bin

# VMD (download dulu, lalu ekstrak)
tar -zxvf vmd-1.9.4a55.bin.LINUXAMD64-CUDA102-OptiX650-OSPRay185-RTXRTRT.opengl.tar.gz
sudo su
./configure
cd src
make install
# buat PATH ke folder bin berisi executable vmd
```

---

## 2. File Parameter (.mdp) yang Dibutuhkan

Siapkan 5 file di folder kerja: `ions.mdp`, `em.mdp`, `nvt.mdp`, `npt.mdp`, `md.mdp`. Isi lengkap tiap file mengikuti standar protokol Lemkul (parameter cutoff, PME, thermostat V-rescale, barostat Berendsen/Parrinello-Rahman). Poin kunci yang **wajib disesuaikan manual**:

|File|Yang harus diubah|
|---|---|
|`nvt.mdp` / `npt.mdp` / `md.mdp`|`tc-grps = Protein_<ID_LIGAND> Water_and_ions` (ganti `<ID_LIGAND>` sesuai nama ligand, mis. `JZ4`)|
|`md.mdp`|`nsteps` sesuai lama simulasi: `500000` = 1 ns, `1000000` = 2 ns, `50000000` = 100 ns (dt = 0.002 ps)|
|`md.mdp` / `nvt.mdp` / `npt.mdp`|`ref_t` = suhu target (default 300 K)|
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
tc-grps                 = Protein_JZ4  Water_and_ions   ; two coupling groups - more accurate  <-- GANTI "JZ4" SESUAI ID LIGAND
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
tc-grps                 = Protein_JZ4  Water_and_ions   ; two coupling groups - more accurate  <-- GANTI "JZ4" SESUAI ID LIGAND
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

; Run parameters
integrator              = md                            ; leap-frog integrator
nsteps                  = 500000                        ; 2 * 500000 = 1000 ps (1 ns)  <-- GANTI SESUAI LAMA SIMULASI
dt                      = 0.002                         ; 2 fs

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
tc-grps                 = Protein_JZ4  Water_and_ions   ; two coupling groups - more accurate  <-- GANTI "JZ4" SESUAI ID LIGAND
tau_t                   = 0.1     0.1                   ; time constant, in ps
ref_t                   = 300     300                   ; reference temperature, one for each group, in K  <-- GANTI SUHU JIKA PERLU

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

## 3. Preparasi Ligand & Protein

```bash
# Pisahkan protein & ligand dari file PDB (contoh 3htb.pdb, ligand JZ4)
grep ATOM 3htb.pdb > Protein.pdb
grep JZ4  3htb.pdb > Ligand.pdb
```

Tambahkan atom H pada `Ligand.pdb` via **UCSF Chimera**: `Tools > Structure Editing > AddH` → `File > Save PDB` (timpa `Ligand.pdb`).

---

## 4. Penyiapan Topologi

### 4.1 Topologi Reseptor (Protein)

```bash
gmx pdb2gmx -f Protein.pdb -ignh
# Pilih force field  : 5  (AMBER99SB)
# Pilih model air     : 1  (TIP3P)
```

Output: `topol.top`, `posre.itp`, `conf.gro`

### 4.2 Topologi Ligand

```bash
conda activate
acpype -i Ligand.pdb
```

Output di folder `Ligand.acpype/`. Pindahkan **`Ligand_NEW.pdb`** dan **`Ligand_GMX.itp`** ke folder kerja, lalu:

```bash
gmx editconf -f Ligand_NEW.pdb -o jz4_fix.gro
```

### 4.3 Penyatuan Topologi (manual, pakai text editor)

1. **conf.gro**: salin baris koordinat ligand dari `jz4_fix.gro` ke bagian bawah `conf.gro` (sebelum baris box vector terakhir). Jumlahkan total atom di baris ke-2 (`total_protein + total_ligand`).
2. **topol.top**: tambahkan `#include "Ligand_GMX.itp"` tepat di bawah `#include "amber99sb.ff/forcefield.itp"`.
3. Di bagian `[ molecules ]` paling bawah `topol.top`, tambahkan:
    
    ```
    Ligand    1
    ```
    

---

## 5. Penambahan Ion

```bash
# Buat box simulasi (dodecahedron, jarak 1.0 nm)
gmx editconf -f conf.gro -o newbox.gro -bt dodecahedron -d 1.0

# Tambahkan pelarut (air)
gmx solvate -cp newbox.gro -cs spc216.gro -p topol.top -o solv.gro

# Siapkan sistem untuk penambahan ion
gmx grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr

# Netralkan sistem dengan NaCl
gmx genion -s ions.tpr -o solv_ions.gro -p topol.top -pname NA -nname CL -neutral
# Pilih grup: 15 (SOL)
```

---

## 6. Minimisasi Energi

```bash
gmx grompp -f em.mdp -c solv_ions.gro -p topol.top -o em.tpr
gmx mdrun -v -deffnm em
```

Cek hasil (`Potential Energy` harus negatif & stabil):

```bash
gmx energy -f em.edr -o minimenergi.xvg   # pilih: 10 0
xmgrace minimenergi.xvg
```

---

## 7. Ekuilibrasi (NVT → NPT)

### 7.1 Position restraint ligand

```bash
gmx genrestr -f jz4_fix.gro -o posre_ligand.itp   # pilih grup: 2 (ligand)
```

Tambahkan di `topol.top`:

```
; Ligand position restraints
#ifdef POSRES
#include "posre_ligand.itp"
#endif
```

### 7.2 Index file (gabungkan Protein + Ligand)

```bash
gmx make_ndx -f em.gro -o index.ndx
# ketik: 1 | 13   (Protein | JZ4)  → lalu q
```

### 7.3 NVT (ekuilibrasi suhu)

> Pastikan `tc-grps` di `nvt.mdp` sudah diganti `Protein_JZ4 Water_and_ions`

```bash
gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -n index.ndx -o nvt.tpr
gmx mdrun -v -deffnm nvt &
tail -f nvt.log   # pantau progres
```

### 7.4 NPT (ekuilibrasi tekanan)

> Pastikan `tc-grps` di `npt.mdp` sudah disesuaikan juga

```bash
gmx grompp -f npt.mdp -c nvt.gro -t nvt.cpt -r nvt.gro -p topol.top -n index.ndx -o npt.tpr
gmx mdrun -v -s npt.tpr -deffnm npt &
tail -f npt.log
```

---

## 8. Simulasi Produksi (MD)

> Edit `md.mdp`: `nsteps` (lama simulasi) & `tc-grps` sesuai ID ligand

```bash
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -n index.ndx -o md.tpr
gmx mdrun -v -s md.tpr -deffnm md &
```

---

## 9. Ekstraksi & Persiapan Trajectory

```bash
# Center protein di box, buang PBC
gmx trjconv -s md.tpr -f md.xtc -o md_center.xtc -center -pbc mol -ur compact
# pilih: 1 (center) → 0 (output)

# Ekstrak frame tunggal (mis. t = 0 ns)
gmx trjconv -s md.tpr -f md_center.xtc -o start.pdb -dump 0

# Fit rotasi+translasi untuk visualisasi halus
gmx trjconv -s md.tpr -f md.xtc -o md.xtc -fit rot+trans
# pilih: 4 (Backbone) → 0 (System)
```

---

## 10. Analisis Hasil (semua pakai `xmgrace <file>.xvg` untuk visualisasi)

|Analisis|Command|
|---|---|
|Energi minimisasi|`gmx energy -f em.edr -o minimenergi.xvg` → pilih `10 0`|
|Suhu (NVT)|`gmx energy -f nvt.edr -o temp.xvg` → pilih `15 0`|
|Tekanan (NPT)|`gmx energy -f npt.edr -o pressure.xvg` → pilih `16 0`|
|Siapkan trajectory analisis|`gmx trjconv -s md.tpr -f md.xtc -o analisis.xtc -pbc mol -ur compact` → pilih `0`|
|RMSD (Backbone)|`gmx rms -s md.tpr -f analisis.xtc -o rmsd.xvg -tu ns` → pilih `4` lalu `4`|
|RMSD Protein-Ligand|`gmx rms -s md.tpr -f analisis.xtc -o rmsd_pro_lig.xvg -tu ns` → pilih `1` lalu `13`|
|RMSF per atom|`gmx rmsf -s md.tpr -f analisis.xtc -o rmsf_atom.xvg` → pilih `4`|
|RMSF per residu|`gmx rmsf -s md.tpr -f analisis.xtc -res -o rmsf_rec.xvg` → pilih `4`|
|Radius of Gyration|`gmx gyrate -s md.tpr -f md.xtc -o gyration.xvg` → pilih `4`|
|SASA|`gmx sasa -s md.tpr -f md.xtc -o sasa.xvg` → pilih `4`|
|Ikatan Hidrogen|`gmx hbond -s md.tpr -f md.xtc -num hbond.xvg` → pilih `1` lalu `13`|

---

## 11. Visualisasi Struktur & Pergerakan

### 11.1 Chimera (struktur statis)

```bash
gmx editconf -f md.gro -o MD_visual.pdb
```

`File > Open > MD_visual.pdb` → `Presets > Interactive 1 (Ribbons)` → `Presets > Publication 3` Fokus ke ligand: `Select > Residue > JZ4` → `Actions > Focus` → `Actions > Color > Red`

### 11.2 VMD (video pergerakan molekul)

Buat file `vmd.tcl` berisi script representasi (NewCartoon untuk protein, Licorice untuk ligand & residu sekitar 8 Å, HBonds untuk ikatan hidrogen). Jalankan:

```bash
vmd md.gro md.xtc -e vmd.tcl
```

Klik tombol ▶ pada VMD Main untuk memutar animasi.

---

## 12. Perhitungan MMGBSA & MMPBSA

### 12.1 Persiapan

```bash
gmx editconf -f md.tpr -o md.pdb        # pastikan protein dalam box
gmx make_ndx -n index.ndx               # pilih 1 | 13 → q

gmx trjconv -s md.tpr -f md.xtc -o md_noPBC.xtc -pbc mol -center -n -ur compact
# pilih: 0 (center) → 0 (output)

gmx trjconv -s md.tpr -f md_noPBC.xtc -o md_fit.xtc -n -fit rot+trans   # opsional
# pilih: 0 → 0

conda activate gmxMMPBSA
```

Salin file **`Ligand_bcc_gaff2.mol2`** dari folder `Ligand.acpype/` ke folder kerja.

### 12.2 MMGBSA

Buat `mmpbsa.in`:

```ini
&general
sys_name="Prot-Lig-ST",
startframe=5,
endframe=14,
forcefields="oldff/leaprc.ff99SB,leaprc.gaff2"
/
&gb
igb=5, saltcon=0.150,
/
```

Jalankan:

```bash
gmx_MMPBSA -O -i mmpbsa.in -cs md.tpr -ci index.ndx -cg 1 13 -ct md_noPBC.xtc -lm Ligand_bcc_gaff2.mol2
```

Hasil: `FINAL_RESULTS_MMPBSA.dat` (bagian **GENERALIZED BORN**)

### 12.3 MMPBSA

Duplikat folder kerja, ubah isi `mmpbsa.in` menjadi:

```ini
&general
startframe=5, endframe=15, interval=5,
forcefields="oldff/leaprc.ff99SB,leaprc.gaff2"
/
&pb
istrng=0.15, fillratio=4.0
/
```

Jalankan perintah yang sama:

```bash
gmx_MMPBSA -O -i mmpbsa.in -cs md.tpr -ci index.ndx -cg 1 13 -ct md_noPBC.xtc -lm Ligand_bcc_gaff2.mol2
```

Hasil: `FINAL_RESULTS_MMPBSA.dat` (bagian **POISSON BOLTZMANN**)

### 12.4 Visualisasi Hasil MMPBSA/MMGBSA (GUI)

```bash
gmx_MMPBSA_ana
```

Buka chart Delta → GGAS, GSOLV, EGB/EPB, TOTAL, dll.

### 12.5 Istilah Kunci pada `FINAL_RESULTS_MMPBSA.dat`

|Istilah|Arti|
|---|---|
|VDWAALS|Kontribusi van der Waals (MM)|
|EEL|Energi elektrostatik (MM)|
|EPB / EGB|Kontribusi elektrostatik energi solvasi (PB/GB)|
|ESURF = ENPOLAR + EDISPER|Kontribusi nonpolar energi solvasi|
|GGAS|Energi fase gas|
|GSOLV|Energi solvasi total|
|ΔTOTAL|**Binding free energy** akhir (kkal/mol) — semakin negatif → ikatan protein-ligand semakin baik (tanpa memperhitungkan entropi)|

---

## 13. Alternatif: Preparasi Input via CHARMM-GUI (tanpa acpype manual)

1. Daftar & login di **charmm-gui.org** (gunakan email institusi).
2. `Solution Builder` → masukkan PDB ID (mis. `3htb`) → `Next Step`.
3. Centang `Protein` & `Hetero` (ligand, mis. JZ4) → `Next Step`.
4. Pilih `Use Antechamber to generate CHARMM top & par files` → `the SDF file from RCSB` → `Next Step`.
5. Ganti ion default (KCl) → `Add Simple Ion Type` → pilih `NaCl`, hapus baris KCl (klik `-`) → `Calculate Solvent Composition` → `Next Step`.
6. System Size → `Next Step` (default).
7. Force Field: pilih **AMBER**, centang `Hydrogen mass repartitioning`, centang `GROMACS`, pilih `NPT Ensemble`, set `Temperature` → `Next Step`.
8. Download `download.tgz`, ekstrak → masuk folder `gromacs/`.
9. Edit `.mdp` sesuai kebutuhan (`nsteps`, `ref_t`).

### Jalankan simulasi (folder `gromacs/`)

```bash
# Minimisasi
gmx grompp -f step4.0_minimization.mdp -o step4.0_minimization.tpr -c step3_input.gro -r step3_input.gro -p topol.top -n index.ndx -maxwarn -1
gmx mdrun -v -deffnm step4.0_minimization

# Ekuilibrasi
gmx grompp -f step4.1_equilibration.mdp -o step4.1_equilibration.tpr -c step4.0_minimization.gro -r step3_input.gro -p topol.top -n index.ndx
gmx mdrun -v -deffnm step4.1_equilibration

# Produksi
gmx grompp -f step5_production.mdp -o step5_1.tpr -c step4.1_equilibration.gro -p topol.top -n index.ndx
gmx mdrun -v -deffnm step5_1
```

Analisis (RMSD, RMSF, Rg, SASA, H-bond) & visualisasi (Chimera/VMD) menggunakan command yang **sama seperti Bagian 10–11**, cukup ganti `md.tpr`/`md.xtc` → `step5_1.tpr`/`step5_1.xtc`.

---

## Referensi

Purnawan Pontana Putra & Junaidin. _Simulasi Molecular Dynamics Protein-Ligand, Perhitungan MMPBSA dan MMGBSA menggunakan GROMACS_. Future Science, INBIO Indonesia, 2022. ISBN 978-623-98383-3-1.
# Simulasi MD Protein-Ligand, MMPBSA & MMGBSA dengan GROMACS

> Diringkas dari: _Simulasi Molecular Dynamics Protein-Ligand, Perhitungan MMPBSA dan MMGBSA menggunakan GROMACS_ (Purnawan Pontana Putra & Junaidin, INBIO 2022). Contoh kasus: protein **3HTB** dengan ligand yang kodenya diseragamkan menjadi **LIG**.

> ⚠️ **Penting sebelum mulai:** semua file parameter, nama file, dan command di tutorial ini memakai kode ligand **`LIG`** (huruf kapital semua). Ganti dulu kode residu ligand asli (3 huruf pada baris `HETATM`) di file kompleks/ligand menjadi `LIG`, sesuai langkah di **Bagian 3**. Kalau kode tidak diganti, nama grup `Protein_LIG` di file `.mdp` dan index tidak akan cocok, dan `grompp` akan error.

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
|`nvt.mdp` / `npt.mdp` / `md.mdp`|`tc-grps = Protein_LIG Water_and_ions` (sudah diisi; berlaku jika kode ligand sudah diganti menjadi `LIG`)|
|`md.mdp`|`nsteps` sesuai lama simulasi (lihat **tabel konversi ns → nsteps** di bawah)|
|`md.mdp` / `nvt.mdp` / `npt.mdp`|`ref_t` = suhu target (default 300 K)|

### ⏱️ Konversi Lama Simulasi (ns) → `nsteps` di `md.mdp`

GROMACS tidak membaca lama simulasi dalam ns, tetapi dalam **jumlah langkah (`nsteps`)**. Hitung dulu sebelum mengedit `md.mdp`.

**Rumus:**

```
nsteps = (lama simulasi dalam ns × 1000) / dt
```

- `× 1000` → mengubah ns menjadi ps (1 ns = 1000 ps)
- `dt` → ukuran langkah dalam ps (di tutorial ini `dt = 0.002` ps = 2 fs)

Jadi, dengan `dt = 0.002`: **`nsteps = lama simulasi (ns) × 500000`**

**Contoh:** ingin simulasi 50 ns → 50 × 1000 = 50.000 ps → 50.000 / 0.002 = **25.000.000** → tulis `nsteps = 25000000`

**Tabel cepat (dt = 0.002 ps):**

|Lama simulasi|Dalam ps|`nsteps`|Jumlah frame di `md.xtc`*|
|---|---|---|---|
|1 ns|1.000 ps|`500000`|101|
|10 ns|10.000 ps|`5000000`|1.001|
|20 ns|20.000 ps|`10000000`|2.001|
|50 ns|50.000 ps|`25000000`|5.001|
|100 ns|100.000 ps|`50000000`|10.001|
|200 ns|200.000 ps|`100000000`|20.001|

*Jumlah frame = (lama simulasi dalam ps / 10 ps) + 1, karena `nstxout-compressed = 5000` → 5000 × 0.002 = 10 ps per frame. Angka ini penting untuk menentukan `startframe`/`endframe` di MMGBSA/MMPBSA (**Bagian 12**).

> ⚠️ **Perhatikan:**
> 
> - Kalau `dt` diubah (mis. jadi `0.004` dengan *hydrogen mass repartitioning*), `nsteps` **harus dihitung ulang**: `nsteps = (ns × 1000) / 0.004`.
> - Tulis angka `nsteps` **tanpa titik/koma pemisah ribuan** (mis. `25000000`, bukan `25.000.000`).
> - Sesuaikan juga komentar di baris `nsteps` agar tidak membingungkan saat dibaca ulang.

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
tc-grps                 = Protein_LIG  Water_and_ions   ; two coupling groups - more accurate  <-- kode ligand harus LIG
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
tc-grps                 = Protein_LIG  Water_and_ions   ; two coupling groups - more accurate  <-- kode ligand harus LIG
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
; KONVERSI LAMA SIMULASI -> nsteps
; nsteps = (lama simulasi [ns] x 1000) / dt [ps]
; dengan dt = 0.002 ps  ->  nsteps = lama simulasi [ns] x 500000
;   1 ns   = 500000       |   50 ns  = 25000000
;   10 ns  = 5000000      |   100 ns = 50000000
;   20 ns  = 10000000     |   200 ns = 100000000
; ============================================================

; Run parameters
integrator              = md                            ; leap-frog integrator
nsteps                  = 500000                        ; 500000 x 0.002 ps = 1000 ps = 1 ns  <-- GANTI SESUAI LAMA SIMULASI (lihat tabel di atas)
dt                      = 0.002                         ; 2 fs  <-- jika diubah, hitung ulang nsteps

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
tc-grps                 = Protein_LIG  Water_and_ions   ; two coupling groups - more accurate  <-- kode ligand harus LIG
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

### 3.1 Ganti kode ligand menjadi `LIG` (wajib)

Buka file kompleks (mis. `3htb.pdb`) di text editor. Cari baris `HETATM` milik ligand, lalu lihat kode residunya (3 huruf, kolom 18–20). Ganti kode itu menjadi `LIG`, atau pakai command berikut:

```bash
# Ganti <KODE> dengan kode ligand asli (3 huruf) yang tertulis di baris HETATM
sed -i 's/<KODE>/LIG/g' 3htb.pdb

# Cek hasilnya: semua baris ligand harus sudah bertuliskan LIG
grep LIG 3htb.pdb
```

> Kode asli dan `LIG` sama-sama 3 huruf, jadi posisi kolom PDB tidak bergeser. Jika ligand berasal dari file terpisah (hasil docking, dll.), ganti kodenya di file ligand tersebut dengan cara yang sama.

### 3.2 Pisahkan protein & ligand

```bash
grep ATOM 3htb.pdb > Protein.pdb
grep LIG  3htb.pdb > LIG.pdb
```

Tambahkan atom H pada `LIG.pdb` via **UCSF Chimera**: `Tools > Structure Editing > AddH` → `File > Save PDB` (timpa `LIG.pdb`).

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
acpype -i LIG.pdb
```

Output di folder `LIG.acpype/`. Pindahkan **`LIG_NEW.pdb`** dan **`LIG_GMX.itp`** ke folder kerja. Cek bahwa nama molekul di `[ moleculetype ]` pada `LIG_GMX.itp` adalah `LIG`, lalu:

```bash
gmx editconf -f LIG_NEW.pdb -o LIG_fix.gro
```

### 4.3 Penyatuan Topologi (manual, pakai text editor)

1. **conf.gro**: salin baris koordinat ligand dari `LIG_fix.gro` ke bagian bawah `conf.gro` (sebelum baris box vector terakhir). Jumlahkan total atom di baris ke-2 (`total_protein + total_ligand`).
2. **topol.top**: tambahkan `#include "LIG_GMX.itp"` tepat di bawah `#include "amber99sb.ff/forcefield.itp"`.
3. Di bagian `[ molecules ]` paling bawah `topol.top`, tambahkan:
    
    ```
    LIG    1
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
gmx energy -f em.edr -o minimenergi.xvg   # pilih: 10 0 (Potential)
xmgrace minimenergi.xvg
```

---

## 7. Ekuilibrasi (NVT → NPT)

### 7.1 Position restraint ligand

```bash
gmx genrestr -f LIG_fix.gro -o posre_LIG.itp   # pilih grup: 2 (LIG)
```

Tambahkan di `topol.top`:

```
; Ligand position restraints
#ifdef POSRES
#include "posre_LIG.itp"
#endif
```

### 7.2 Index file (gabungkan Protein + Ligand)

```bash
gmx make_ndx -f em.gro -o index.ndx
# ketik: 1 | 13   (Protein | LIG)  → lalu q
```

> Nomor `13` adalah grup `LIG` pada contoh ini. Cek nomornya di daftar grup yang muncul, karena bisa berbeda tiap sistem. Hasilnya grup baru bernama **`Protein_LIG`**, sama persis dengan `tc-grps` di file `.mdp`.

### 7.3 NVT (ekuilibrasi suhu)

> Pastikan `tc-grps` di `nvt.mdp` sudah diganti `Protein_LIG Water_and_ions`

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

> Edit `md.mdp`: hitung `nsteps` dari lama simulasi (ns) memakai **tabel konversi di Bagian 2**. `tc-grps` sudah `Protein_LIG`.

```bash
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -n index.ndx -o md.tpr
gmx mdrun -v -s md.tpr -deffnm md &
```

> Simulasi panjang bisa dijeda dan dilanjutkan. Lihat **Bagian 14 (Pause & Resume)**.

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
|Energi minimisasi|`gmx energy -f em.edr -o minimenergi.xvg` → pilih `10 0` (Potential)|
|Suhu (NVT)|`gmx energy -f nvt.edr -o temp.xvg` → pilih `16 0` (Temperature)|
|Tekanan (NPT)|`gmx energy -f npt.edr -o pressure.xvg` → pilih `18 0` (Pressure)|
|Siapkan trajectory analisis|`gmx trjconv -s md.tpr -f md.xtc -o analisis.xtc -pbc mol -ur compact` → pilih `0`|
|RMSD (Backbone)|`gmx rms -s md.tpr -f analisis.xtc -o rmsd.xvg -tu ns` → pilih `4` lalu `4`|
|RMSD Protein-Ligand|`gmx rms -s md.tpr -f analisis.xtc -o rmsd_pro_LIG.xvg -tu ns` → pilih `1` lalu `13`|
|RMSF per atom|`gmx rmsf -s md.tpr -f analisis.xtc -o rmsf_atom.xvg` → pilih `4`|
|RMSF per residu|`gmx rmsf -s md.tpr -f analisis.xtc -res -o rmsf_rec.xvg` → pilih `3` (C-alpha)|
|Radius of Gyration|`gmx gyrate -s md.tpr -f md.xtc -o gyration.xvg` → pilih `4`|
|SASA|`gmx sasa -s md.tpr -f md.xtc -o sasa.xvg` → pilih `4`|
|Ikatan Hidrogen|`gmx hbond -s md.tpr -f md.xtc -num hbond.xvg` → pilih `1` lalu `13`|

---

## 11. Visualisasi Struktur & Pergerakan

### 11.1 Chimera (struktur statis)

```bash
gmx editconf -f md.gro -o MD_visual.pdb
```

`File > Open > MD_visual.pdb` → `Presets > Interactive 1 (Ribbons)` → `Presets > Publication 3` Fokus ke ligand: `Select > Residue > LIG` → `Actions > Focus` → `Actions > Color > Red`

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

Salin file **`LIG_bcc_gaff2.mol2`** dari folder `LIG.acpype/` ke folder kerja.

### 12.2 MMGBSA

Buat `mmpbsa.in`:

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

Jalankan:

```bash
gmx_MMPBSA -O -i mmpbsa.in -cs md.tpr -ci index.ndx -cg 1 13 -ct md_noPBC.xtc -lm LIG_bcc_gaff2.mol2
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
gmx_MMPBSA -O -i mmpbsa.in -cs md.tpr -ci index.ndx -cg 1 13 -ct md_noPBC.xtc -lm LIG_bcc_gaff2.mol2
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
3. Centang `Protein` & `Hetero` (ligand) → `Next Step`.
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

## 14. Pause & Resume Simulasi Produksi

> Semua nama file di bagian ini mengikuti output **Bagian 8** (`-deffnm md`), yaitu `md.tpr`, `md.cpt`, `md.log`, `md.xtc`, `md.edr`, dan `md.gro`. Jalankan semua command dari **folder kerja yang sama** dengan simulasi.

### 14.1 ⏸️ Pause Run

Kirim sinyal interrupt supaya checkpoint tersimpan dengan aman:

```bash
killall gmx
```

Verifikasi checkpoint baru tersimpan (cek timestamp-nya):

```bash
ls -la md.cpt
```

> ⚠️ **Jangan** pakai `kill -9`, karena berisiko membuat checkpoint corrupt atau kehilangan progres sejak checkpoint terakhir.

### 14.2 ▶️ Resume Run

Lanjutkan dari checkpoint terakhir dengan GPU offload aktif:

```bash
gmx mdrun -v -s md.tpr -deffnm md -cpi md.cpt -nb gpu -pme gpu -bonded gpu -ntmpi 1 -ntomp 15 -pin on
```

> - `-cpi md.cpt` membuat simulasi melanjutkan langkah terakhir (tidak mulai dari nol). Output baru otomatis disambung ke `md.xtc`, `md.edr`, dan `md.log` yang sama.
> - `-ntomp 15` adalah jumlah thread CPU. Sesuaikan dengan jumlah core komputer masing-masing.
> - Tanpa GPU, hapus opsi `-nb gpu -pme gpu -bonded gpu`.

### 14.3 📊 Monitoring (opsional, buka terminal terpisah)

Cek GPU real-time:

```bash
watch -n 1 nvidia-smi
```

Cek performa aktual (ns/day) dari log:

```bash
grep -A 4 "Performance:" md.log
```

### 14.4 Alias Bash (opsional, supaya tidak mengetik ulang)

Tambahkan ke `~/.bashrc`:

```bash
alias md-pause='killall gmx'
alias md-resume='gmx mdrun -v -s md.tpr -deffnm md -cpi md.cpt -nb gpu -pme gpu -bonded gpu -ntmpi 1 -ntomp 15 -pin on'
```

Aktifkan:

```bash
source ~/.bashrc
```

Pemakaian:

```bash
md-pause
md-resume
```

> Catatan: alias `md-resume` hanya berjalan benar jika terminal sedang berada di folder kerja run (path `md.tpr` dan `md.cpt` bersifat relatif). Untuk alur CHARMM-GUI (**Bagian 13**), ganti `md` menjadi `step5_1`.

---

## Referensi

Purnawan Pontana Putra & Junaidin. _Simulasi Molecular Dynamics Protein-Ligand, Perhitungan MMPBSA dan MMGBSA menggunakan GROMACS_. Future Science, INBIO Indonesia, 2022. ISBN 978-623-98383-3-1.

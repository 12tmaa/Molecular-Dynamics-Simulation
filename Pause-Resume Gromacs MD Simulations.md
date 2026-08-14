## ⏸️ Pause Run

Kirim sinyal interrupt supaya checkpoint tersimpan dengan aman:

```bash
killall gmx
```

Verifikasi checkpoint baru tersimpan (cek timestamp-nya):

```bash
ls -la md-1.cpt
```

> ⚠️ **Jangan** pakai `kill -9` — berisiko checkpoint corrupt atau kehilangan progress sejak checkpoint terakhir.

---

## ▶️ Resume Run

Lanjutkan dari checkpoint terakhir dengan GPU offload aktif:

```bash
gmx mdrun -v -s md-1.tpr -deffnm md-1 -cpi md-1.cpt -nb gpu -pme gpu -bonded gpu -ntmpi 1 -ntomp 15 -pin on
```

---

## 📊 Monitoring (opsional, buka terminal terpisah)

Cek GPU real-time:

```bash
watch -n 1 nvidia-smi
```

Cek performa aktual (ns/day) dari log:

```bash
grep -A 4 "Performance:" md-1.log
```

---

## Alias Bash (opsional, biar tidak ketik ulang)

Tambahkan ke `~/.bashrc`:

```bash
alias md-pause='killall gmx'
alias md-resume='gmx mdrun -v -s md-1.tpr -deffnm md-1 -cpi md-1.cpt -nb gpu -pme gpu -bonded gpu -ntmpi 1 -ntomp 15 -pin on'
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

> Catatan: alias `md-resume` hanya jalan benar kalau terminal sedang berada di folder kerja run (path `.tpr` dan `.cpt` bersifat relatif).
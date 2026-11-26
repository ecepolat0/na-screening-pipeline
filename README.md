# Influenza Nöraminidaz — Sanal Tarama ve MD Doğrulama Pipeline'ı

Influenza nöraminidazı (NA) hedefleyen bir yapı-temelli sanal tarama çalışmasının
tüm aşamalarını kapsayan yardımcı betikler: ligand kütüphanesi hazırlığından
GPU docking'e, etkileşim parmak izi filtresinden MD kurulumuna ve MM-GBSA
konsolidasyonuna kadar.

Betikler bir çalışma sırasında, ihtiyaç duyuldukça yazıldı; her biri tek bir işi
yapar ve tek başına çalıştırılabilir. Ortak nokta, **her adımda sessiz hataya karşı
bir kontrol** bulunması: atom sayısı uyumu, numaralandırma kayması, boş PLIP
raporu, replicate tutarsızlığı gibi sorunlar fark edilmeden geçmesin diye.

> **English summary:** Helper scripts for a structure-based virtual screening
> campaign against influenza neuraminidase — library preparation (Meeko/RDKit),
> batched GPU docking (Vina-GPU / QuickVina2-GPU), triplicate reconciliation,
> PLIP-based consensus interaction fingerprint filtering, GROMACS complex setup,
> ProLIF interaction-occupancy analysis with crystal-numbering mapping, and
> MM-GBSA consolidation. Code comments and CLI messages are in Turkish.

---

## İçindekiler

- [Pipeline akışı](#pipeline-akışı)
- [Dizin yapısı](#dizin-yapısı)
- [Kurulum](#kurulum)
- [Aşama aşama kullanım](#aşama-aşama-kullanım)
- [Tasarım notları](#tasarım-notları)
- [Sınırlamalar](#sınırlamalar)
- [Lisans ve atıf](#lisans-ve-atıf)

---

## Pipeline akışı

```
   Ligand kütüphanesi (SDF, Gypsum-DL çıktısı)
                │
                ▼
   [01] Meeko ile PDBQT dönüşümü  ──►  batch'lere bölme (symlink)
                │
                ▼
   [02] Vina-GPU / QuickVina2-GPU  ──►  batch batch docking, 3 replicate
                │
                ▼
   [03] Affinite sıralama  ──►  triplicate uzlaştırma  ──►  en iyi poz çıkarma
                │                                              │
                │                                              ▼
                │                                        PDBQT ──► PDB
                ▼
   [04] Reseptör + ligand birleştirme  ──►  PLIP (toplu)  ──►  parmak izi
            │                                                    │
            │  referans inhibitörlerden konsensüs kriteri  ◄──────┘
            ▼
        konfigürasyonlar arası birleştirme (WT su setleri + H274Y mutant)
                │
                ▼
   [05] GROMACS kurulumu: .gro birleştirme, topoloji yamalama,
        kristal suları koruma, molekül sırası senkronizasyonu
                │
                ▼
   [06] MD analizi: RMSD platosu, ProLIF etkileşim doluluğu,
        kalıntı numaralarının kristal numaralandırmasına köprülenmesi
                │
                ▼
   [07] MM-GBSA sonuçlarının birleştirilmesi ve yapısal aile bazında konsolidasyon
```

İki noktada kasıtlı bir **yanılsama kırıcı** var:

- **Replicate uzlaştırma (03):** tek bir docking koşusunun skoru nihai afinite
  sayılmaz; üç replicate ikili karşılaştırılır ve tutarsızlık etiketlenir
  (`CONSISTENT`, `OUTLIER_EXCLUDED`, `AMBIGUOUS`, `NO_CONSENSUS`...).
- **Yapısal aile konsolidasyonu (07):** birbirine çok benzeyen reseptör
  setlerinde üç kez geçmek *bağımsız üç kanıt değildir*. Setler Jaccard
  benzerliğine göre ailelere ayrılır ve kanıt gücü **kaç farklı ailede**
  geçtiğinden hesaplanır.

---

## Dizin yapısı

| Klasör | Ne yapar |
|---|---|
| `01_library_prep/` | SDF kütüphanesini PDBQT'ye çevirir, docking için batch'lere böler |
| `02_docking/` | Vina-GPU batch'lerini sırayla, kaldığı yerden devam edebilecek şekilde koşturur |
| `03_pose_triage/` | Afiniteye göre sıralama, top-N listeleri, replicate uzlaştırma, en iyi pozun çıkarılması |
| `04_interaction_filter/` | PLIP ile etkileşim parmak izi; referans inhibitörlerden türetilen konsensüs kriterine göre filtre |
| `05_md_setup/` | GROMACS kompleks kurulumu: `.gro` birleştirme, topoloji yamalama, kristal suları, molekül sırası |
| `06_md_analysis/` | RMSD platosu, etkileşim doluluğu (ProLIF), kristal numaralandırmasına köprü, son-N-ns enerjisi |
| `07_mmgbsa/` | MM-GBSA `.dat` dosyalarının birleştirilmesi ve ligand bazında konsolidasyonu |
| `workflows/` | 6G01 / 5NWE kristal kompleksleri için adım adım, elle kopyalanacak kurulum listesi |

### Betikler

**01 — Kütüphane hazırlığı**

| Betik | İşi |
|---|---|
| `batch_sdf_to_pdbqt.py` | Tek büyük SDF'yi Meeko ile PDBQT'ye çevirir, `multiprocessing.Pool` ile paralelleştirir, hataları log'a yazar |
| `split_into_batches.py` | ~35 bin ligandlık klasörü N'li batch'lere böler; kopya değil **symlink** kullanır, idempotenttir |

**02 — Docking**

| Betik | İşi |
|---|---|
| `run_vina_gpu_batches.sh` | Batch'leri sırayla koşturur; her batch sonunda `.done` bırakır, kesilirse kaldığı yerden devam eder |
| `run_batches.sh` | Config dosyası listesini sırayla koşturur, her biri için ayrı log tutar, biri çökse de devam eder, sonunda özet tablo basar |

**03 — Poz triyajı**

| Betik | İşi |
|---|---|
| `sort_affinities.py` | Bir çıktı klasöründeki tüm PDBQT'lerin en iyi afinitesini CSV'ye sıralar |
| `top100_hits.py` | Koşul bazında (su konfigürasyonu, WT/H274Y) top-N hit listesi çıkarır; varyantlardan sadece en iyisini tutabilir |
| `reconcile_triplicates.py` | 3 replicate'i ligand bazında birleştirir, tutarlılığı sınıflandırır, uzlaştırılmış skor üretir |
| `extract_best_pose.py` | Replicate'ler arasından en iyi pozu seçip tek modelli PDBQT olarak çıkarır; CSV'deki afiniteyle çapraz kontrol eder |
| `collect_pdbqt.py` | CSV'deki ID listesine göre PDBQT'leri havuzdan ayıklar (alt dizinler dahil, `--dry-run` destekli) |
| `pdbqt_to_pdb_batch.py` | OpenBabel ile toplu PDBQT → PDB dönüşümü (PLIP girdisi için) |

**04 — Etkileşim filtresi**

| Betik | İşi |
|---|---|
| `merge_receptor_ligand.py` | Reseptör + her ligandı tek PDB'de birleştirir. Biopython round-trip'i **kullanmaz**: PDBParser aynı isimli atomu sessizce atıyor, PDBIO ise CONECT yazmıyordu |
| `run_plip_batch.py` | Her kompleks için PLIP'i izole subprocess'te koşturur. PLIP'in XML'i hep `report.xml` adıyla yazma davranışını ayrı alt klasörlerle çözer; boş raporu (sessiz başarısızlık) yakalar |
| `reference_fingerprint.py` | Referans inhibitör komplekslerinden (zanamivir, oseltamivir, peramivir, laninamivir, DANA + H274Y) konsensüs parmak izi türetir |
| `na_consensus_filter.py` | PLIP XML'lerini N2 numaralandırmasındaki kanonik parmak izine çevirir, konsensüs kriterine göre skorlar ve filtreler |
| `na_consensus_merge.py` | Farklı reseptör konfigürasyonlarındaki filtre çıktılarını baz bileşik düzeyinde birleştirir, kaç konfigürasyonda geçtiğini sayar |

**05 — MD kurulumu**

| Betik | İşi |
|---|---|
| `merge_gro.py` | İki `.gro`'yu sabit sütun genişliğini bozmadan birleştirir; **ligandın gerçekten cepte olduğunu** mesafe ölçerek doğrular |
| `patch_topology.py` | `topol.top`'a ligandı tanıtır. `[ molecules ]` sırası `.gro` ile birebir olmak zorunda olduğu için solvate/genion'dan **önce** çalıştırılmalı; yamalanmış dosyayı ikinci kez bozmaz |
| `split_ligand_itp.py` | ParmEd'in tam `.top` çıktısını `#include` edilebilir `LIG_atomtypes.itp` + `LIG.itp` parçalarına böler |
| `add_waters.py` | Kristal/köprü sularını komplekse ligandın hemen ardına ekler, böylece solvate'in suları ile bitişik olur ve genion'un "sürekli grup" şartı bozulmaz |
| `reorder_gro.py` | Bir residue bloğunu `.gro` içinde taşır (genion'un kesintisiz çözücü grubu şartı için). Koordinatlara dokunmaz |
| `sync_sol_count.py` | `.gro`'yu sayıp `topol.top`'un `[ molecules ]` bölümünü düzeltir — "number of coordinates does not match topology" hatasının çözümü |
| `ligand_topoloji_kontrol.py` | Ligandın protonlanma durumunu ve bağ derecelerini kontrol eder; aynı dosyadaki proteini **iç kontrol** olarak kullanır |

**06 — MD analizi**

| Betik | İşi |
|---|---|
| `etkilesim_analizi.py` | Birleşik araç (`md` ve `ref` alt komutları): docked pozdaki etkileşimlerin MD boyunca korunmasını ölçer, numaraları kristal numaralandırmasına çevirir, makaleye uygun şekil çizer |
| `etkilesim_doluluk.py` | Etkileşim doluluğu + PLIP karşılaştırması; PLIP ve ProLIF ölçütlerini **aynı anda** hesaplar |
| `numara_koprusu.py` | MD kalıntı numaralarını dizi hizalamasıyla referans kristal numaralandırmasına köprüler. Kayma sabit değildir (insersiyon/delesyon); kontrol listesiyle doğrulanır |
| `rmsd_plato.py` | RMSD `.xvg` dosyasından blok istatistiği çıkarır, platoyu grafikler |
| `last_ns_energy.py` | `gmx_MMPBSA FINAL.csv`'den son X ns'lik bölümün enerjilerini hesaplar |

**07 — MM-GBSA**

| Betik | İşi |
|---|---|
| `merge_mmgbsa_results.py` | `ALL_RESULTS.dat` + yeniden koşulan `.dat` dosyalarını birleştirir; yeniden koşulanlar eski satırların **yerine** geçer |
| `consolidate_mmgbsa.py` | Ligand bazında konsolide eder: kaç farklı yapısal ailede geçti, mutantta geçti mi, su bağımlılığı sınıfı, `dG_GB` istatistikleri |

---

## Kurulum

Conda önerilir (rdkit, openbabel, prolif, plip pip'te sorunlu olabiliyor):

```bash
conda env create -f environment.yml
conda activate na-screening
```

Yalnızca pip ile:

```bash
pip install -r requirements.txt
```

Bu ortama **dahil olmayan**, ayrıca kurulması gereken harici araçlar:

| Araç | Nerede gerekiyor |
|---|---|
| **GROMACS** (`gmx`) | 05, 06 — kompleks kurulumu ve MD |
| **Vina-GPU / QuickVina2-GPU** | 02 — docking (bayrak adları fork'a göre değişir, `--help` ile doğrulayın) |
| **AmberTools** (`antechamber`, `parmchk2`, `tleap`, `sqm`) + **ParmEd** | `workflows/` — ligand parametrizasyonu |
| **gmx_MMPBSA** | 07 — MM-GBSA |
| **Gypsum-DL** | 01 öncesi — kütüphane protonasyon/tautomer/stereo varyantları |

---

## Aşama aşama kullanım

Her betik `-h` ile kendi kullanımını yazar. Tipik bir akış:

```bash
# [01] kütüphane -> PDBQT -> batch'ler
python 01_library_prep/batch_sdf_to_pdbqt.py          # ayarlar dosya başındaki CONFIG bloğunda
python 01_library_prep/split_into_batches.py ligandlar/ batches/ --batch-size 8000

# [02] docking (yolları kendi kurulumunuza göre düzenleyin)
bash 02_docking/run_vina_gpu_batches.sh

# [03] sıralama ve triyaj
python 03_pose_triage/sort_affinities.py results/ -o 3TI3_sorted.csv
python 03_pose_triage/reconcile_triplicates.py rep1.csv rep2.csv rep3.csv -o top500_reconciled.csv
python 03_pose_triage/extract_best_pose.py --csv top500_reconciled.csv
python 03_pose_triage/pdbqt_to_pdb_batch.py --in-dir top500_best_pose_pdbqt --out-dir top500_pdb

# [04] PLIP ve konsensüs filtresi
python 04_interaction_filter/merge_receptor_ligand.py \
    --receptor receptor.pdb --ligand-dir top500_pdb --out-dir top500_complex_pdb --limit 5
python 04_interaction_filter/run_plip_batch.py \
    --in-dir top500_complex_pdb --out-dir top500_plip_out --jobs 4
python 04_interaction_filter/na_consensus_filter.py consensus refs/*.xml
python 04_interaction_filter/na_consensus_filter.py filter top500_plip_out/*.xml -o top500_fp.csv --strict
python 04_interaction_filter/na_consensus_merge.py \
    --wt nowater=wt_0w.csv 1w=wt_1w.csv 2w=wt_2w.csv 4w=wt_4w.csv \
    --mutant h274y=mut.csv -o consensus.csv --min-configs 3

# [05] MD kurulumu  (SIRA ÖNEMLİ: solvate/genion'dan ÖNCE)
python 05_md_setup/merge_gro.py receptor_processed.gro LIG.gro complex.gro
python 05_md_setup/split_ligand_itp.py LIG_full.top LIG
python 05_md_setup/patch_topology.py topol.top LIG
python 05_md_setup/add_waters.py kaynak.pdb complex.gro topol.top
# ... gmx solvate / genion ...
python 05_md_setup/sync_sol_count.py solv_clean.gro topol.top

# [06] analiz
python 06_md_analysis/rmsd_plato.py rmsd_lig.xvg --blok 5
python 06_md_analysis/etkilesim_analizi.py md -s prot_lig.pdb -f fit.xtc -l LIG \
    --docked docked_kompleks.pdb --begin 20 --step 10 \
    --ref 3TI4.pdb --ref-ad N2 --kisa -o kompleks1

# [07] MM-GBSA
python 07_mmgbsa/merge_mmgbsa_results.py ALL_RESULTS.dat --rerun WT_6g01=yeni/6g01_GBSA.dat -o MMGBSA_FINAL.csv
python 07_mmgbsa/consolidate_mmgbsa.py ALL_RESULTS.dat -o consolidated_hits.csv --wide
```

`workflows/workflow_6G01_5NWE.bash` **baştan sona çalıştırılmak için değildir.**
Numaralı blokları (`[x.y]`) sırayla kopyalayıp terminale yapıştırmak, her bloğun
`KONTROL` satırına bakıp sonraki bloğa geçmek üzere yazılmıştır.

---

## Tasarım notları

Birkaç betik, fark edilmesi zor bir hatayı önlemek için özellikle belirli
şekilde yazıldı. Değiştirmeden önce bakmaya değer:

- **`[ molecules ]` sırası `.gro` atom sırasıyla birebir aynı olmalı.** Bu yüzden
  `patch_topology.py` solvate/genion'dan önce çalışmalı; betik, sırayı bozacak
  durumda kendini durduruyor.
- **Kristal suları ligandın hemen ardına eklenir** (`add_waters.py`). Böylece
  solvate'in ekleyeceği sularla bitişik olurlar; aksi halde genion "SOL grubu
  sürekli değil" diye durur. genion'a yalnızca bulk su verilir, kristal su
  iyonla değişmez.
- **Kalıntı numarası kayması sabit bir sayı değildir** (`numara_koprusu.py`).
  İnsersiyon/delesyonlar yüzünden bölgeye göre değişir; köprü dizi
  hizalamasıyla kurulur ve bilinen aktif bölge kalıntılarıyla doğrulanır.
- **PLIP tek girdi modunda XML'i hep `report.xml` yazar**, dosya adına göre
  isimlendirmez. `run_plip_batch.py` her kompleksi ayrı alt klasöre yazıp sonra
  taşır — yoksa 500 dosya aynı raporun üzerine yazardı.
- **Element tahmini iki harfli elementleri bozabilir.** `merge_receptor_ligand.py`
  önce PDB'nin 77-78. kolonunu okur; aksi halde Cl → C, Br → **B** olup halojen
  bağı tespiti tamamen kaybolur.
- **PDBQT dosyasındaki MODEL 1 en iyi pozdur**, ama `extract_best_pose.py` yine de
  `REMARK VINA RESULT` değerini CSV'yle karşılaştırıp uyuşmazlığı bildirir.

---

## Sınırlamalar

- Birkaç betiğin ayarları dosya başındaki bir **CONFIG bloğunda** sabit
  (`reference_fingerprint.py` içindeki `COMPLEXES` listesi,
  `consolidate_mmgbsa.py` içindeki `CLUSTERS`, `reconcile_triplicates.py`
  içindeki kolon adları ve eşik). Kendi kurulumunuza göre düzenlemeniz gerekir;
  komut satırı argümanı olarak dışarı çıkarılmış değiller.
- `na_consensus_filter.py` içindeki N1 kalıntı haritasının bir kısmı 6G01 PLIP
  çıktısından doğrudan gözlendi; geri kalanı bölgesel offsetten çıkarıldı ve
  **doğrulanmadı**. `--strict` ile çalıştırın: residue tipi uyuşmazsa hata verir.
- Yorumlar, CLI mesajları ve bazı dosya/fonksiyon adları Türkçedir.
- Betikler tek bir hedef ailesi (influenza NA) ve tek bir araç zinciri
  (Gypsum-DL → Vina-GPU → PLIP → GROMACS → gmx_MMPBSA) için yazıldı. Genel
  amaçlı bir kütüphane değildir.

---

## Lisans ve atıf

MIT — ayrıntılar için [LICENSE](LICENSE).

Bu betikleri bir çalışmada kullanırsanız atıf yapmanız gerekmez ama sevinirim.
Kullandığınız araçları (RDKit, Meeko, AutoDock Vina / Vina-GPU, PLIP, ProLIF,
MDAnalysis, GROMACS, AmberTools, gmx_MMPBSA) ise kendi atıf yönergelerine göre
anmayı unutmayın.

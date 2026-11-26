"""
PLIP XML re-docking kompleksleri -> konsensus etkilesim parmak izi (fingerprint)

Girdi : 5 wild-type + 1 H274Y mutant referans ligand/reseptor kompleksinin
        PLIP XML raporlari (plip -f complex.pdb -x ile uretilir)
Cikti : - reference_fingerprint_full.csv   (gozlenen tum pattern'ler, siralı)
        - reference_fingerprint_core.json  (top500 taramasinda kullanilacak
                                             "core" kriter seti)
        - konsola: numaralandirma tutarlilik kontrolu + WT<->H274Y farklari

Kullanim: asagidaki COMPLEXES listesini kendi dosya/hetid/varyant
bilgilerinizle doldurup `python3 reference_fingerprint.py` calistirin.
"""

from collections import defaultdict
import json
import pandas as pd
from plip.exchange.xml import PlipXML

# ----------------------------------------------------------------------
# 1) KENDI VERINIZLE DOLDURUN
#    label   : okunabilir bir isim (ciktida bu gorunecek)
#    xml     : PLIP'in ürettiği .xml dosyasinin yolu
#    hetid   : o dosyadaki referans ligandin PLIP hetid'i (rapor.txt'de
#              gordugunuz gibi, orn. "LNV"). Ayni dosyada birden fazla
#              hetero-grup olabilir (CA, GOL, ACT...); script sadece
#              belirttiginiz hetid'i secer.
#    variant : "WT" veya "H274Y"
# ----------------------------------------------------------------------
COMPLEXES = [
    {"label": "WT_1_zanamivir",   "xml": "xml/complex1.xml", "hetid": "ZMR", "variant": "WT"},
    {"label": "WT_2_oseltamivir", "xml": "xml/complex2.xml", "hetid": "G39", "variant": "WT"},
    {"label": "WT_3_peramivir",   "xml": "xml/complex3.xml", "hetid": "XXX", "variant": "WT"},
    {"label": "WT_4_laninamivir", "xml": "xml/complex4.xml", "hetid": "LNV", "variant": "WT"},
    {"label": "WT_5_DANA",        "xml": "xml/complex5.xml", "hetid": "DAN", "variant": "WT"},
    {"label": "H274Y_mutant",     "xml": "xml/complex6.xml", "hetid": "XXX", "variant": "H274Y"},
]

# Konsensus esigi: bir pattern kac WT kompleksinde gorulursen "core"
# (top500 taramasinda aranacak kriter) sayilsin? 5/5 cok kati olabilir -
# amodiaquine makalesi tam da bu yuzden sabit bir "hepsi ortak" filtresi
# yerine siralama kullanmisti (bkz. Fig. 3/4). 4/5 ile baslayip
# reference_fingerprint_full.csv'ye bakarak ayarlayabilirsiniz.
CORE_MIN_WT_COUNT = 4

# H274Y mutasyon pozisyonu - restype tutarlilik kontrolunde bu pozisyon
# haric tutulur (WT'de HIS, mutantta TYR beklenir, bu bir hata degildir).
MUTATION_RESNR = 274

OUTPUT_CSV = "reference_fingerprint_full.csv"
OUTPUT_JSON = "reference_fingerprint_core.json"


# ----------------------------------------------------------------------
# 2) XML -> BSite yukleme
# ----------------------------------------------------------------------
def load_bsite(xml_path, target_hetid):
    """Bir PLIP XML dosyasindan, belirtilen hetid'e sahip binding site'i
    dondurur. Ayni dosyada CA/GOL/ACT gibi baska hetero-gruplar olsa da
    sadece hedeflenen ligandi secer."""
    parsed = PlipXML(xml_path)
    matches = [bs for bs in parsed.bsites.values() if bs.hetid == target_hetid]
    if not matches:
        available = sorted({bs.hetid for bs in parsed.bsites.values()})
        raise ValueError(
            f"{xml_path}: hetid='{target_hetid}' bulunamadi. "
            f"Bu dosyadaki mevcut hetid'ler: {available}"
        )
    if len(matches) > 1:
        found = [bs.bsid for bs in matches]
        print(f"  UYARI: {xml_path} icinde '{target_hetid}' icin birden "
              f"fazla binding site var ({found}); ilki kullaniliyor.")
    return matches[0]


def load_all_complexes(complexes):
    loaded = []
    for c in complexes:
        print(f"Okunuyor: {c['label']:<20s} <- {c['xml']}  (hetid={c['hetid']})")
        bsite = load_bsite(c["xml"], c["hetid"])
        loaded.append({"label": c["label"], "variant": c["variant"], "bsite": bsite})
    return loaded


# ----------------------------------------------------------------------
# 3) Bir binding site'tan (etkilesim_tipi, resnr) anahtarlarini cikar
# ----------------------------------------------------------------------
def interaction_keys(bsite):
    """{(interaction_type, resnr): restype} sozlugu dondurur.

    Not: metal_complexes kasitli olarak DISARIDA birakildi. Ca2+
    koordinasyonu, ligand farmakoforunun bir parcasi degil, ayri bir
    yapisal kontrol konusu (bkz. onceki sohbetimiz - dogru pozun imzasi
    ligandin bu bolgeye HIC girmemesiydi)."""
    keys = {}

    def add(items, itype):
        for it in items:
            keys[(itype, it.resnr)] = it.restype

    add(bsite.hydrophobics, "hydrophobic")
    add(bsite.hbonds, "hbond")
    add(bsite.wbridges, "water_bridge")
    add(bsite.sbridges, "salt_bridge")
    add(bsite.pi_stacks, "pi_stack")
    add(bsite.pi_cations, "pi_cation")
    add(bsite.halogens, "halogen_bond")
    return keys


# ----------------------------------------------------------------------
# 4) Kalinti numaralandirma tutarlilik kontrolu
# ----------------------------------------------------------------------
def check_residue_numbering(loaded, mutation_resnr=MUTATION_RESNR):
    """Ayni resnr'nin farkli komplekslerde farkli restype'a (aa) sahip
    olup olmadigini kontrol eder - erken numaralandirma-uyumsuzlugu
    uyarisi icin. bs_residues, sadece etkilesimde olanlari degil,
    cebin yakinindaki TUM kalintilari icerdigi icin daha kapsamli bir
    kontrol saglar."""
    resnr_to_restypes = defaultdict(set)
    resnr_to_detail = defaultdict(lambda: defaultdict(list))
    for c in loaded:
        for res in c["bsite"].bs_res:
            resnr_to_restypes[res["resnr"]].add(res["aa"])
            resnr_to_detail[res["resnr"]][res["aa"]].append(c["label"])

    problems = {}
    for resnr, restypes in resnr_to_restypes.items():
        if resnr == mutation_resnr:
            continue
        if len(restypes) > 1:
            problems[resnr] = dict(resnr_to_detail[resnr])
    return problems


# ----------------------------------------------------------------------
# 5) Konsensus tablosunu olustur
# ----------------------------------------------------------------------
def build_consensus_table(loaded):
    wt = [c for c in loaded if c["variant"] == "WT"]
    mut = [c for c in loaded if c["variant"] != "WT"]
    n_wt_total = len(wt)

    per_label_keys = {c["label"]: interaction_keys(c["bsite"]) for c in loaded}
    restype_seen = defaultdict(set)
    for keys in per_label_keys.values():
        for k, rtype in keys.items():
            restype_seen[k].add(rtype)

    wt_labels = [c["label"] for c in wt]
    mut_labels = [c["label"] for c in mut]

    all_keys = set()
    for keys in per_label_keys.values():
        all_keys.update(keys.keys())

    rows = []
    for itype, resnr in all_keys:
        present_wt = [l for l in wt_labels if (itype, resnr) in per_label_keys[l]]
        present_mut = [l for l in mut_labels if (itype, resnr) in per_label_keys[l]]
        rows.append({
            "interaction_type": itype,
            "resnr": resnr,
            "restype": "/".join(sorted(restype_seen[(itype, resnr)])),
            "n_wt": len(present_wt),
            "n_wt_total": n_wt_total,
            "wt_complexes": ", ".join(present_wt),
            "in_mutant": len(present_mut) > 0,
            "mutant_complexes": ", ".join(present_mut),
            "is_core": len(present_wt) >= CORE_MIN_WT_COUNT,
        })

    df = pd.DataFrame(rows).sort_values(
        ["n_wt", "interaction_type", "resnr"], ascending=[False, True, True]
    ).reset_index(drop=True)
    return df


# ----------------------------------------------------------------------
# 6) Ana calisma akisi
# ----------------------------------------------------------------------
def main():
    loaded = load_all_complexes(COMPLEXES)
    n_wt = sum(1 for c in COMPLEXES if c["variant"] == "WT")

    print("\nKalinti numaralandirma kontrolu...")
    problems = check_residue_numbering(loaded)
    if problems:
        print(f"  UYARI: asagidaki pozisyonlarda komplekslerarasi restype "
              f"farkliligi var (mutasyon pozisyonu {MUTATION_RESNR} haric - "
              f"numaralandirma tutarsizligi olabilir, kontrol edin):")
        for resnr, detail in sorted(problems.items()):
            print(f"    {resnr}: {detail}")
    else:
        print("  Sorun yok - tum komplekslerde kalinti numaralandirmasi tutarli.")

    df = build_consensus_table(loaded)
    df.to_csv(OUTPUT_CSV, index=False)
    print(f"\nTum pattern'ler kaydedildi -> {OUTPUT_CSV}  ({len(df)} satir)")

    core = df[df["is_core"]]
    print(f"\nCore fingerprint (>= {CORE_MIN_WT_COUNT}/{n_wt} WT kompleksinde): "
          f"{len(core)} pattern")
    if len(core):
        print(core[["interaction_type", "resnr", "restype", "n_wt", "in_mutant"]]
              .to_string(index=False))

    core_records = core[["interaction_type", "resnr", "restype"]].to_dict("records")
    with open(OUTPUT_JSON, "w", encoding="utf-8") as f:
        json.dump(core_records, f, indent=2, ensure_ascii=False)
    print(f"\nCore fingerprint top500 taramasi icin kaydedildi -> {OUTPUT_JSON}")

    lost_in_mutant = core[~core["in_mutant"]]
    if len(lost_in_mutant):
        print(f"\nWT core'da olup mutantta KAYBOLAN {len(lost_in_mutant)} "
              f"etkilesim (direnc mekanizmasi acisindan ilginc olabilir):")
        print(lost_in_mutant[["interaction_type", "resnr", "restype", "n_wt"]]
              .to_string(index=False))


if __name__ == "__main__":
    main()

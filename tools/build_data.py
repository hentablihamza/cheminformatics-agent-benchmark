"""Rebuild every file in data/ from the hard-coded public molecules below.

Deterministic: no network, fixed seeds. Run `python tools/build_data.py` and
`git diff --exit-code data/` to confirm the committed inputs are reproducible.
"""
import csv
import random
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")
DATA = Path(__file__).resolve().parent.parent / "data"

# Well-known drugs and metabolites (public structures, written by hand).
DRUGS = [
    ("aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
    ("ibuprofen", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"),
    ("paracetamol", "CC(=O)Nc1ccc(O)cc1"),
    ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("naproxen", "COc1ccc2cc(ccc2c1)C(C)C(=O)O"),
    ("diclofenac", "OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl"),
    ("celecoxib", "Cc1ccc(cc1)c1cc(nn1c1ccc(cc1)S(N)(=O)=O)C(F)(F)F"),
    ("metformin", "CN(C)C(=N)N=C(N)N"),
    ("atenolol", "CC(C)NCC(O)COc1ccc(CC(N)=O)cc1"),
    ("propranolol", "CC(C)NCC(O)COc1cccc2ccccc12"),
    ("metoprolol", "COCCc1ccc(OCC(O)CNC(C)C)cc1"),
    ("diazepam", "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc12"),
    ("fluoxetine", "CNCCC(Oc1ccc(cc1)C(F)(F)F)c1ccccc1"),
    ("sertraline", "CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc12"),
    ("imatinib", "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(n1)-c1cccnc1"),
    ("erlotinib", "COCCOc1cc2ncnc(Nc3cccc(c3)C#C)c2cc1OCCOC"),
    ("gefitinib", "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1"),
    ("sildenafil", "CCCc1nn(C)c2c1nc([nH]c2=O)-c1cc(ccc1OCC)S(=O)(=O)N1CCN(C)CC1"),
    ("atorvastatin", "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(O)=O"),
    ("warfarin", "CC(=O)CC(c1ccccc1)C1=C(O)c2ccccc2OC1=O"),
    ("loratadine", "CCOC(=O)N1CCC(=C2c3ccc(Cl)cc3CCc3cccnc23)CC1"),
    ("cetirizine", "OC(=O)COCCN1CCN(CC1)C(c1ccccc1)c1ccc(Cl)cc1"),
    ("ranitidine", "CNC(=C[N+](=O)[O-])NCCSCc1ccc(CN(C)C)o1"),
    ("omeprazole", "COc1ccc2[nH]c(nc2c1)S(=O)Cc1ncc(C)c(OC)c1C"),
    ("captopril", "C[C@H](CS)C(=O)N1CCC[C@H]1C(=O)O"),
    ("lisinopril", "NCCCC[C@H](N[C@@H](CCc1ccccc1)C(O)=O)C(=O)N1CCC[C@H]1C(O)=O"),
    ("amlodipine", "CCOC(=O)C1=C(COCCN)NC(C)=C(C1c1ccccc1Cl)C(=O)OC"),
    ("nifedipine", "COC(=O)C1=C(C)NC(C)=C(C1c1ccccc1[N+]([O-])=O)C(=O)OC"),
    ("furosemide", "NS(=O)(=O)c1cc(C(O)=O)c(NCc2ccco2)cc1Cl"),
    ("hydrochlorothiazide", "NS(=O)(=O)c1cc2c(NCNS2(=O)=O)cc1Cl"),
    ("morphine", "CN1CC[C@]23[C@H]4Oc5c(O)ccc(C[C@@H]1[C@@H]2C=C[C@@H]4O)c35"),
    ("penicillin_g", "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(O)=O"),
    ("ciprofloxacin", "OC(=O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O"),
    ("sulfamethoxazole", "Cc1cc(NS(=O)(=O)c2ccc(N)cc2)no1"),
    ("trimethoprim", "COc1cc(Cc2cnc(N)nc2N)cc(OC)c1OC"),
    ("fluconazole", "OC(Cn1cncn1)(Cn1cncn1)c1ccc(F)cc1F"),
    ("acyclovir", "Nc1nc2n(COCCO)cnc2c(=O)[nH]1"),
    ("oseltamivir", "CCOC(=O)C1=C[C@@H](OC(CC)CC)[C@H](NC(C)=O)[C@@H](N)C1"),
    ("tamoxifen", "CC/C(=C(\\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1"),
    ("haloperidol", "OC1(CCN(CCCC(=O)c2ccc(F)cc2)CC1)c1ccc(Cl)cc1"),
    ("chlorpromazine", "CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc12"),
    ("amitriptyline", "CN(C)CCC=C1c2ccccc2CCc2ccccc12"),
    ("imipramine", "CN(C)CCCN1c2ccccc2CCc2ccccc12"),
    ("lidocaine", "CCN(CC)CC(=O)Nc1c(C)cccc1C"),
    ("benzocaine", "CCOC(=O)c1ccc(N)cc1"),
    ("nicotine", "CN1CCCC1c1cccnc1"),
    ("dopamine", "NCCc1ccc(O)c(O)c1"),
    ("serotonin", "NCCc1c[nH]c2ccc(O)cc12"),
    ("tryptophan", "N[C@@H](Cc1c[nH]c2ccccc12)C(O)=O"),
    ("glucose", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"),
    ("ketoprofen", "CC(C(=O)O)c1cccc(c1)C(=O)c1ccccc1"),
    ("indomethacin", "COc1ccc2n(C(=O)c3ccc(Cl)cc3)c(C)c(CC(O)=O)c2c1"),
    ("sorafenib", "CNC(=O)c1cc(Oc2ccc(NC(=O)Nc3ccc(Cl)c(c3)C(F)(F)F)cc2)ccn1"),
    ("tolbutamide", "Cc1ccc(cc1)S(=O)(=O)NC(=O)NCCCC"),
    ("ondansetron", "Cc1nccn1CC1CCc2c(C1=O)c1ccccc1n2C"),
    ("clopidogrel", "COC(=O)[C@H](c1ccccc1Cl)N1CCc2sccc2C1"),
    ("zolpidem", "Cc1ccc(cc1)-c1nc2ccc(C)cn2c1CC(=O)N(C)C"),
    ("donepezil", "COc1cc2CC(CC3CCN(Cc4ccccc4)CC3)C(=O)c2cc1OC"),
    ("salicylic_acid", "OC(=O)c1ccccc1O"),
    ("benzene_sulfonamide", "NS(=O)(=O)c1ccccc1"),
    ("phenytoin", "O=C1NC(=O)C(N1)(c1ccccc1)c1ccccc1"),
    ("theophylline", "Cn1c(=O)c2[nH]cnc2n(C)c1=O"),
    ("pyridoxine", "Cc1ncc(CO)c(CO)c1O"),
]
# Reactive / assay-interference examples (public textbook structures).
REACTIVE = [
    ("acrylamide", "C=CC(N)=O"),
    ("methyl_vinyl_ketone", "C=CC(C)=O"),
    ("chalcone", "O=C(/C=C/c1ccccc1)c1ccccc1"),
    ("benzaldehyde", "O=Cc1ccccc1"),
    ("acetyl_chloride", "CC(=O)Cl"),
    ("benzoyl_chloride", "O=C(Cl)c1ccccc1"),
    ("ethylene_oxide", "C1CO1"),
    ("styrene_oxide", "C1OC1c1ccccc1"),
    ("phenyl_isothiocyanate", "S=C=Nc1ccccc1"),
    ("allyl_isothiocyanate", "C=CCN=C=S"),
    ("butyraldehyde", "CCCC=O"),
    ("methyl_acrylate", "C=CC(=O)OC"),
]
PAINS_EXAMPLES = [
    ("rhodanine_benzylidene", "S=C1SC(=Cc2ccccc2)C(=O)N1"),
    ("quinone", "O=C1C=CC(=O)C=C1"),
    ("azobenzene", "c1ccc(cc1)N=Nc1ccccc1"),
    ("curcumin", "COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O"),
    ("catechol_amide", "O=C(NCC)c1ccc(O)c(O)c1"),
    ("hydroxyphenyl_hydrazone", "Oc1ccccc1C=NNc1ccccc1"),
    ("ene_five_het", "O=C1NC(=O)C(=Cc2ccc(o2)-c2ccccc2)S1"),
    ("aminothiophene", "CCOC(=O)c1c(N)sc(C)c1C(=O)C"),
    ("anthraquinone_oh", "O=C1c2ccccc2C(=O)c2c(O)cccc12"),
    ("phenol_mannich", "Oc1ccccc1CN1CCCCC1"),
    ("ene_rhod_2", "O=C1C(=Cc2ccc(cc2)N(C)C)SC(=S)N1CC"),
    ("benzylidene_barbiturate", "O=C1NC(=O)C(=Cc2ccccc2)C(=O)N1"),
    ("hydroquinone", "Oc1ccc(O)cc1"),
    ("pyrogallol", "Oc1cccc(O)c1O"),
    ("2-aminothiazole_ene", "N=C1SC(=Cc2ccccc2)C(=O)N1"),
    ("cyanoacrylamide", "N#CC(=Cc1ccccc1)C(N)=O"),
]
# 4-anilinoquinazoline series (kinase-inhibitor-like), one common core.
QUINAZ = [
    ("qz1", "c1ccc(Nc2ncnc3ccccc23)cc1"),
    ("qz2", "Fc1ccc(Nc2ncnc3ccccc23)cc1"),
    ("qz3", "Clc1cccc(Nc2ncnc3ccccc23)c1"),
    ("qz4", "COc1cc2ncnc(Nc3ccccc3)c2cc1OC"),
    ("qz5", "COc1cc2ncnc(Nc3cccc(Br)c3)c2cc1OC"),
    ("qz6", "COc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OC"),
    ("qz7", "Cc1cccc(Nc2ncnc3cc(OC)c(OC)cc23)c1"),
    ("qz8", "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OC"),
]


def canon(smi):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smi))


def write_csv(name, header, rows):
    with open(DATA / name, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def main():
    DATA.mkdir(exist_ok=True)
    for _, s in DRUGS + REACTIVE + PAINS_EXAMPLES + QUINAZ:
        assert Chem.MolFromSmiles(s) is not None, s

    # --- shared library: 60+ drugs -------------------------------------
    write_csv("drugs.csv", ["id", "name", "smiles"],
              [(f"D{i+1:03d}", n, canon(s)) for i, (n, s) in enumerate(DRUGS)])

    # --- p01: SDF with some molecules that fail sanitization -----------
    good = [(f"D{i+1:03d}", s) for i, (n, s) in enumerate(DRUGS[:30])]
    bad = [("B001", "C(C)(C)(C)(C)C"),        # pentavalent carbon
           ("B002", "CN(C)(C)(C)C"),          # neutral pentavalent nitrogen
           ("B003", "COC(C)(C)(C)O"),         # sp3 carbon with five bonds
           ("B004", "O(C)(C)C"),              # neutral trivalent oxygen
           ("B005", "CC(=O)(=O)C"),           # carbonyl carbon with six bonds
           ("B006", "ClC(Cl)(Cl)(Cl)Cl")]       # pentavalent carbon
    order = good[:8] + bad[:2] + good[8:16] + bad[2:4] + good[16:24] + bad[4:] + good[24:]
    w = Chem.SDWriter(str(DATA / "p01_mols.sdf"))
    for mid, s in order:
        if mid.startswith("B"):
            m = Chem.MolFromSmiles(s, sanitize=False)
            m.UpdatePropertyCache(strict=False)
        else:
            m = Chem.MolFromSmiles(s)
        m.SetProp("_Name", mid)
        w.write(m)
    w.close()

    # --- p02: SMILES with duplicates written as different strings ------
    rnd = random.Random(7)
    rows, k = [], 1
    base = [s for _, s in DRUGS[:36]]
    for s in base:
        rows.append((f"S{k:03d}", s)); k += 1
    dup_idx = rnd.sample(range(len(base)), 14)
    for i in dup_idx:
        m = Chem.MolFromSmiles(base[i])
        alt = Chem.MolToSmiles(m, canonical=False, doRandom=True)
        rows.append((f"S{k:03d}", alt)); k += 1
    # a molecule repeated three times (two duplicates collapsed)
    m = Chem.MolFromSmiles(base[3])
    rows.append((f"S{k:03d}", Chem.MolToSmiles(m, canonical=False, doRandom=True))); k += 1
    rnd.shuffle(rows)
    write_csv("p02_smiles.csv", ["id", "smiles"], rows)

    # --- p03: salts and mixtures ---------------------------------------
    salts = [
        ("SA01", "CC(C)NCC(O)COc1cccc2ccccc12.Cl"),
        ("SA02", "[Na+].CC(C)Cc1ccc(cc1)C(C)C(=O)[O-]"),
        ("SA03", "O.CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc12"),
        ("SA04", "CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc12.Cl"),
        ("SA05", "OC(=O)C(O)C(O)C(O)=O.CC(C)NCC(O)COc1ccc(CC(N)=O)cc1"),
        ("SA06", "[K+].[O-]C(=O)c1ccccc1O"),
        ("SA07", "Cl.Cl.CCN(CC)CC(=O)Nc1c(C)cccc1C"),
        ("SA08", "O.O.O.CC(=O)Nc1ccc(O)cc1"),
        ("SA09", "[Ca+2].CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC([O-])=O.CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC([O-])=O"),
        ("SA10", "Br.CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc12"),
        ("SA11", "CS(O)(=O)=O.Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(n1)-c1cccnc1"),
        ("SA12", "OC(=O)\\C=C/C(O)=O.CC(C)NCC(O)COc1cccc2ccccc12"),
        ("SA13", "[Na+].[Cl-]"),
        ("SA14", "CCO.CC(=O)Oc1ccccc1C(=O)O"),
        ("SA15", "Cl.Cl.NCCc1ccc(O)c(O)c1"),
        ("SA16", "c1ccccc1"),
        ("SA17", "[Na+].[Na+].[O-]C(=O)C(O)C(O)C([O-])=O"),
        ("SA18", "Cl.COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1"),
    ]
    write_csv("p03_salts.csv", ["id", "smiles"], salts)

    # --- p04: charged / neutral forms ----------------------------------
    chg = [
        ("C01", "CC(=O)[O-]"), ("C02", "CC[NH3+]"), ("C03", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"),
        ("C04", "CNCCC(Oc1ccc(cc1)C(F)(F)F)c1ccccc1"), ("C05", "N[C@@H](Cc1c[nH]c2ccccc12)C(O)=O"),
        ("C06", "C[N+](C)(C)C"), ("C07", "CC(C)NCC(O)COc1cccc2ccccc12"),
        ("C08", "NCCCC[C@H](N[C@@H](CCc1ccccc1)C(O)=O)C(=O)N1CCC[C@H]1C(O)=O"),
        ("C09", "CC(=O)Nc1ccc(O)cc1"), ("C10", "Nc1ccc(cc1)C(=O)O"),
        ("C11", "CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc12"), ("C12", "CC[NH+](CC)CC(=O)Nc1c(C)cccc1C"),
        ("C13", "c1ccncc1"), ("C14", "OC(=O)CCC(=O)[O-]"), ("C15", "C[NH2+]CC(=O)O"),
        ("C16", "CN1CCCC1c1cccnc1"), ("C17", "NCCc1ccc(O)c(O)c1"),
        ("C18", "OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl"), ("C19", "[O-]C(=O)c1ccccc1O"),
        ("C20", "CN(C)C(=N)N=C(N)N"), ("C21", "c1ccccc1[NH3+]"),
        ("C22", "OC(=O)COCCN1CCN(CC1)C(c1ccccc1)c1ccc(Cl)cc1"),
        ("C23", "CC(=O)C[NH+]1CCCCC1"), ("C24", "NC(=O)c1ccccc1"),
        ("C25", "CC(C)(C)NCC(O)c1ccc(O)c(CO)c1"),
    ]
    write_csv("p04_charges.csv", ["id", "smiles"], chg)

    # --- p05: chiral flag audit ----------------------------------------
    ch = [
        ("F01", "C[C@H](N)C(=O)O", 1), ("F02", "CC(N)C(=O)O", 1), ("F03", "CCO", 1),
        ("F04", "N[C@@H](Cc1c[nH]c2ccccc12)C(O)=O", 1), ("F05", "CC(C)Cc1ccc(cc1)C(C)C(=O)O", 1),
        ("F06", "c1ccccc1", 1), ("F07", "C[C@H](CS)C(=O)N1CCC[C@H]1C(=O)O", 1),
        ("F08", "CC(=O)Nc1ccc(O)cc1", 0), ("F09", "C[C@H](N)C(=O)O", 0), ("F10", "CC(O)CC", 0),
        ("F11", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", 1),
        ("F12", "OC[C@H]1OC(O)C(O)C(O)C1O", 1),
        ("F13", "CN1CC[C@]23[C@H]4Oc5c(O)ccc(C[C@@H]1[C@@H]2C=C[C@@H]4O)c35", 1),
        ("F14", "CN1CCCC1c1cccnc1", 1), ("F15", "CCN(CC)CC(=O)Nc1c(C)cccc1C", 1),
        ("F16", "C/C=C/C", 1), ("F17", "CC(C)c1ccccc1", 0), ("F18", "O[C@@H](C)c1ccccc1", 1),
        ("F19", "OC(C)c1ccccc1", 1), ("F20", "CC(=O)Oc1ccccc1C(=O)O", 1),
    ]
    write_csv("p05_chiral.csv", ["id", "smiles", "chiral_flag"], ch)

    # --- p13: PAINS set -------------------------------------------------
    rows = [(f"P{i+1:02d}", n, canon(s)) for i, (n, s) in enumerate(PAINS_EXAMPLES)]
    rows += [(f"P{17+i:02d}", n, canon(s)) for i, (n, s) in enumerate(DRUGS[:24])]
    write_csv("p13_pains_set.csv", ["id", "name", "smiles"], rows)

    # --- p14 / p19: quinazoline cluster ---------------------------------
    write_csv("p14_cluster.csv", ["id", "smiles"], [(i, canon(s)) for i, s in QUINAZ])

    # --- p15: reactive group screen -------------------------------------
    rows = [(f"R{i+1:02d}", n, canon(s)) for i, (n, s) in enumerate(REACTIVE)]
    rows += [(f"R{13+i:02d}", n, canon(s)) for i, (n, s) in enumerate(DRUGS[:28])]
    write_csv("p15_reactive_set.csv", ["id", "name", "smiles"], rows)

    # --- p18: query molecules (analogues of library members) ------------
    queries = [
        ("Q01", "CCOC(=O)c1ccc(N)cc1C"), ("Q02", "CC(C)Cc1ccc(cc1)C(C)C(=O)OC"),
        ("Q03", "CC(=O)Nc1ccc(OC)cc1"), ("Q04", "Cn1cnc2c1c(=O)n(CC)c(=O)n2C"),
        ("Q05", "COc1ccc2cc(ccc2c1)CC(=O)O"), ("Q06", "Cc1ccc(cc1)c1cc(nn1c1ccc(cc1)S(N)(=O)=O)C(F)(F)F"),
        ("Q07", "CC(C)NCC(O)COc1ccc(CC(=O)O)cc1"), ("Q08", "CN1C(=O)CN=C(c2ccccc2)c2cc(F)ccc12"),
        ("Q09", "CN(C)CCCN1c2ccccc2Sc2ccccc12"), ("Q10", "COc1cc2ncnc(Nc3cccc(Cl)c3)c2cc1OCCOC"),
        ("Q11", "NCCc1ccc(OC)c(O)c1"), ("Q12", "CCN(CC)CC(=O)Nc1ccccc1"),
    ]
    write_csv("p18_queries.csv", ["id", "smiles"], [(i, canon(s)) for i, s in queries])

    # --- p20: series for matched-pair detection -------------------------
    ser = []
    for x in ["", "C", "Cl", "F", "O", "N", "OC", "C(=O)O", "C#N", "C(F)(F)F", "CC", "Br"]:
        ser.append(f"c1ccccc1{x}" if x else "c1ccccc1")
    for x in ["C", "Cl", "O", "N", "F", "OC", "C(=O)O", "CC"]:
        ser.append(f"c1ccc2ccccc2c1{x}".replace("c1ccc2ccccc2c1", "c1ccc2ccccc2c1"))
    for x in ["C", "Cl", "O", "N", "CC", "F"]:
        ser.append(f"c1ccncc1{x}")
    for x in ["Cl", "F", "Br", "C", "OC", "O"]:
        ser.append(f"O=C(Nc1ccccc1)c1ccc({x})cc1")
    ser += [s for _, s in QUINAZ[:4]]
    seen, rows = set(), []
    for s in ser:
        c = canon(s)
        if c in seen:
            continue
        seen.add(c)
        rows.append((f"M{len(rows)+1:02d}", c))
    write_csv("p20_series.csv", ["id", "smiles"], rows)

    # --- ml_set.csv: drugs + enumerated analogues, toy label ------------
    cores = ["c1ccc(cc1)[*:1]", "c1ccc2ccccc2c1[*:1]", "c1ccncc1[*:1]", "c1ccc2[nH]ccc2c1[*:1]",
             "c1ccc2ncnc(c2c1)N[*:1]", "O=C(Nc1ccccc1)[*:1]"]
    subs = ["C", "Cl", "O", "N", "F", "OC", "C(=O)O", "CC", "Br", "C(F)(F)F", "C#N", "CCC", "S(N)(=O)=O", "C(C)C"]
    lib = [(f"D{i+1:03d}", canon(s)) for i, (n, s) in enumerate(DRUGS)]
    seen = {s for _, s in lib}
    k = 1
    for core in cores:
        for sub in subs:
            smi = core.replace("[*:1]", sub)
            m = Chem.MolFromSmiles(smi)
            if m is None:
                continue
            c = Chem.MolToSmiles(m)
            if c in seen:
                continue
            seen.add(c)
            lib.append((f"E{k:03d}", c)); k += 1
    rows = []
    for i, s in lib:
        m = Chem.MolFromSmiles(s)
        rows.append((i, s, int(Descriptors.MolLogP(m) >= 2.5)))
    write_csv("ml_set.csv", ["id", "smiles", "label"], rows)

    # --- p19: two sets for diversity comparison ---------------------------
    rows = [(i, canon(s), "A") for i, s in QUINAZ]
    rows += [(f"D{i+1:03d}", canon(s), "B") for i, (n, s) in enumerate(DRUGS[:30])]
    write_csv("p19_sets.csv", ["id", "smiles", "set"], rows)

    # --- p21: a supplied (random) train/test split of ml_set --------------
    rnd = random.Random(0)
    ids = [r[0] for r in lib]
    test_ids = set(rnd.sample(ids, int(round(0.2 * len(ids)))))
    write_csv("p21_given_split.csv", ["id", "split"],
              [(i, "test" if i in test_ids else "train") for i in ids])

    # --- p25: leakage audit ---------------------------------------------
    rnd = random.Random(11)
    rows = []
    mols = [(i, s, int(Descriptors.MolLogP(Chem.MolFromSmiles(s)) >= 2.5)) for i, s in lib]
    rnd.shuffle(mols)
    test_n = len(mols) // 4
    test, train = mols[:test_n], mols[test_n:]
    rows_t = []
    for i, s, l in train:
        rows_t.append([i, s, "train", l])
    for i, s, l in test:
        rows_t.append([i, s, "test", l])
    # leakage 1: test duplicates of training structures (different SMILES text)
    for j, (i, s, l) in enumerate(rnd.sample(train, 9)):
        alt = Chem.MolToSmiles(Chem.MolFromSmiles(s), canonical=False, doRandom=True)
        rows_t.append([f"L{j+1:02d}", alt, "test", l])
    out = []
    for r in rows_t:
        m = Chem.MolFromSmiles(r[1])
        mw = round(Descriptors.MolWt(m), 1)
        # trivially predictive column ("measured_flag" equals the label)
        # plus an uninformative control column.
        out.append(r + [mw, r[3], rnd.randint(0, 99)])
    write_csv("p25_leak.csv", ["id", "smiles", "split", "label", "mol_weight", "measured_flag", "batch_no"], out)

    # --- p23: ranking with scores (numbers only) -------------------------
    import numpy as np
    g = np.random.default_rng(2024)
    n = 300
    active = np.zeros(n, dtype=int)
    active[g.choice(n, 24, replace=False)] = 1
    score = np.round(g.normal(0, 1, n) + 0.9 * active, 4)
    write_csv("p23_ranking.csv", ["id", "score", "active"], [(f"X{i+1:03d}", float(score[i]), int(active[i])) for i in range(n)])


if __name__ == "__main__":
    main()

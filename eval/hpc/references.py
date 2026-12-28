#!/usr/bin/env python3
"""references.py REPBASE_DIR OUT.fa SPECIES[;SPECIES...] [MORE.fa...]: curated reference library of one genome for
RepeatMasker, as "name#Class/Subclass": the Repbase entries of these species (exact names) and any further libraries
that have such names already, exact duplicates left out. Class words of Repbase are translated by the table below, which is
fixed before any result is seen. A few old entries have a description in place of the class; they become Unknown and are listed."""
import collections, glob, re, sys
TE = {**{k: "LTR/" + k for k in ("Gypsy", "Copia", "DIRS")}, "BEL": "LTR/Pao", "ERV1": "LTR/ERV1", "ERV2": "LTR/ERVK", "ERV3": "LTR/ERVL", "ERV4": "LTR/ERV4", "Lentivirus": "LTR/ERV-Lenti", "Endogenous Retrovirus": "LTR/ERV",
      "LTR Retrotransposon": "LTR", "Caulimoviridae": "LTR/Caulimovirus", "Mariner/Tc1": "DNA/TcMar", "hAT": "DNA/hAT", "MuDR": "DNA/MULE-MuDR", "EnSpm": "DNA/CMC-EnSpm", "EnSpm/CACTA": "DNA/CMC-EnSpm", "Transib": "DNA/CMC-Transib", "Chapaev": "DNA/CMC-Chapaev",
      "piggyBac": "DNA/PiggyBac", "P": "DNA/P", "Merlin": "DNA/Merlin", "Harbinger": "DNA/PIF-Harbinger", "ISL2EU": "DNA/PIF-ISL2EU", "Kolobok": "DNA/Kolobok", "Polinton": "DNA/Maverick", "Helitron": "RC/Helitron", "Sola1": "DNA/Sola-1", "Sola2": "DNA/Sola-2", "Sola3": "DNA/Sola-3", "Sola": "DNA/Sola",
      "Academ": "DNA/Academ", "Ginger1": "DNA/Ginger-1", "Ginger2/TDD": "DNA/Ginger-2", "Zator": "DNA/Zator", "Zisupton": "DNA/Zisupton", "Dada": "DNA/Dada", "Novosib": "DNA/Novosib", "Rehavkus": "DNA/MULE-NOF", "IS3EU": "DNA/IS3EU", "IS481EU": "DNA/IS481EU", "Plavaka": "DNA/CMC-EnSpm", "DNA transposon": "DNA",
      **{"Crypton" + x: "DNA/Crypton" + ("-" + x if x else "") for x in ("", "A", "F", "I", "S", "V")},
      "L1": "LINE/L1", "Tx1": "LINE/L1-Tx1", "L2": "LINE/L2", "L2A": "LINE/L2", "L2B": "LINE/L2", "CR1": "LINE/CR1", "Rex1": "LINE/Rex-Babar", "Crack": "LINE/L2", "Daphne": "LINE/L2", "Kiri": "LINE/L2", "RTE": "LINE/RTE", "RTEX": "LINE/RTE-X", "RTETP": "LINE/RTE", "Proto2": "LINE/Proto2", "Proto1": "LINE/L1",
      "R1": "LINE/R1", "R2": "LINE/R2", "R4": "LINE/R2", "NeSL": "LINE/R2-NeSL", "Hero": "LINE/R2-Hero", "CRE": "LINE/CRE", "I": "LINE/I", "Nimb": "LINE/I-Nimb", "Ingi": "LINE/I", "Vingi": "LINE/I", "Jockey": "LINE/I-Jockey", "Loa": "LINE/R1-LOA", "Outcast": "LINE/I", "Tad1": "LINE/Tad1", "RandI": "LINE/RandI", "RandI/Dualen": "LINE/Dualen",
      "Ambal": "LINE", "Non-LTR Retrotransposon": "LINE", "Penelope": "PLE", "Penelope/Poseidon": "PLE", "Neptune": "PLE/Neptune", "Naiad/Chlamys": "PLE/Naiad", "Nematis": "PLE", "Athena": "PLE", "Coprina": "PLE", "Hydra": "PLE",
      "SINE": "SINE", "SINE1/7SL": "SINE/7SL", "SINE2/tRNA": "SINE/tRNA", "SINE3/5S": "SINE/5S", "SINE4": "SINE", "SINEU": "SINE/U", "Transposable Element": "Unknown", "Interspersed Repeat": "Unknown", "Integrated Virus": "Unknown", "DNA Virus": "Unknown", "Multicopy gene": None, "Pseudogene": None, "rRNA": None, "tRNA": None, "snRNA": None, "Simple Repeat": None,
      "Troyka": "LTR", "LTR": "LTR", "Long terminal repeat": "LTR", "LTR retrotransposon": "LTR", "endogenous retrovirus": "LTR/ERV", "Lokiretrovirus": "LTR/ERV", "MITE": "DNA", "P-element": "DNA/P", "SINEU/snRNA": "SINE/U", "satellite": "Satellite",
      "Nonautonomous": "Unknown", "Interspersed repeat": "Unknown", "(CA)n related": None, "5S_DM": None, "HSFAU": None, "RCH2": None, "DMFTZ": None, "DMFUSHI": None, "ALAD": None,
      "Satellite": "Satellite", "SAT": "Satellite", "MSAT": "Satellite", "Minisatellite": "Satellite"}
# the three-letter code of Wicker et al. and the words of single libraries
CODE = {"DTA": "DNA/hAT", "DTC": "DNA/CMC-EnSpm", "DTH": "DNA/PIF-Harbinger", "DTM": "DNA/MULE-MuDR", "DTT": "DNA/TcMar", "DTB": "DNA/PiggyBac", "DTP": "DNA/P", "DTX": "DNA", "DHH": "RC/Helitron", "Helitron": "RC/Helitron", "RLC": "LTR/Copia", "RLG": "LTR/Gypsy", "RLX": "LTR",
        "BelPao": "LTR/Pao", "Copia": "LTR/Copia", "Ty1Copia": "LTR/Copia", "Gypsy": "LTR/Gypsy", "Ty3Gypsy": "LTR/Gypsy", "MITE": "DNA", "TIR": "DNA", "Unclassified": "Unknown", "unknown": "Unknown", "Retroposon": "Unknown",
        "Mariner": "DNA/TcMar", "Pogo": "DNA/TcMar", "Mutator": "DNA/MULE-MuDR", "Mutator-like": "DNA/MULE-MuDR", "PiggyBac": "DNA/PiggyBac", "TRIM": "LTR", "DIRS": "LTR/DIRS", "Loner": "LINE/I"}
def norm(c):
    """class of a library in RepeatMasker's words"""
    c = re.sub(r"\?|_LowConf|_LowCopy|_WeirdRegion|_Chimeric|_ClassI*$", "", c)
    if ":" in c:
        w = c.split(":")
        for x in reversed(w):
            if CODE.get(x) or TE.get(x): return CODE.get(x) or TE[x]
        return {"TIR": "DNA", "LTR": "LTR", "LINE": "LINE"}.get(w[0], "Unknown")
    if c.startswith("TIR/Tc1"): return "DNA/TcMar"
    a, _, b = c.partition("/")
    if CODE.get(b) and a in ("DNA", "MITE", "TIR", "LTR", "RC"): return a if CODE[b] == "Unknown" else CODE[b]
    return CODE.get(c, CODE.get(a, a) if a in ("MITE", "Unclassified", "Retroposon", "TRIM", "DIRS") else c) or "Unknown"
def fasta(p):
    h, s = None, []
    for l in open(p, errors="replace"):
        if l[0] == ">":
            if h is not None: yield h, "".join(s)
            h, s = l[1:].rstrip("\n"), []
        else: s.append(re.sub("[^A-Za-z]", "", l))
    if h is not None: yield h, "".join(s)
if __name__ == "__main__":
    d, out, species, more = sys.argv[1], sys.argv[2], set(sys.argv[3].split(";")), sys.argv[4:]
    seen, n, bad, names = set(), collections.Counter(), collections.Counter(), collections.Counter()
    with open(out, "w") as o:
        def put(name, c, s, src):
            s = re.sub("[^ACGT]", "N", s.upper())
            if s in seen or len(s) - s.count("N") < 30: n[src, "double or too short"] += 1; return
            seen.add(s); name = re.sub(r"[^A-Za-z0-9_.\-]", "_", name)[:40]; names[name] += 1
            if names[name] > 1: name += f"_{names[name]}"
            o.write(f">{name}#{c}\n{s}\n"); n[src, c.split("/")[0]] += 1; n[src, "all"] += 1
        for p in sorted(glob.glob(d + "/*.ref")):
            if p.endswith("simple.ref"): continue
            for h, s in fasta(p):
                t = [x.strip() for x in h.split("\t")]
                if len(t) < 3 or t[2] not in species: continue
                if t[1] not in TE: bad[t[1]] += 1
                if TE.get(t[1], "") is None: n["Repbase", "genes left out"] += 1; continue
                put(t[0], TE.get(t[1], "Unknown"), s, "Repbase")
        for p in more:
            for h, s in fasta(p):
                w = h.split(); a, _, c = w[0].partition("#")
                if not c and len(w) > 1: c = w[1]
                c = norm(c)
                if re.match(r"(?:rRNA|tRNA|snRNA|scRNA|srpRNA|RNA|Simple_repeat|Low_complexity|Artefact|ARTEFACT|Segmental|Low|Simple|rDNA|Unclassified_LowComplexity)\b", c): n[p, "genes left out"] += 1; continue
                put(a, c, s, p)
    for k, v in sorted(n.items()): print(out.split("/")[-1], *k, v, sep="\t")
    if bad: print("no class word:", ", ".join(sorted(bad)))
    if sum(bad.values()) > 0.1 * max(1, n["Repbase", "all"]): sys.exit("too many entries without a class")

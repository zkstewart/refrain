#!/usr/bin/env python3
"""evidence.py DOWNLOADS OUTDIR THREADS: the two protein sources of the judge, from outside of both tools.

te.hmm   transposon protein profiles of REXdb (v4.0 plants, v3.1 animals), GyDB 2 (Ty1/copia, Ty3/gypsy, retroviruses; also of fungi), Yuan & Wessler
         (transposases) and Kapitonov et al. (LINE reverse transcriptases). refrain's profiles come from Pfam, Dfam,
         RepeatPeps, Repbase and the Citrus library, RepeatClassifier uses RepeatPeps and Dfam. Left out are
         domains that host proteins have as well: chromodomains, aspartic proteases, dUTPases, helicases, accessory
         proteins of viruses. They are kept in shared.hmm.
host.fa  Swiss-Prot without viruses, without proteins whose name speaks of transposons or that are called uncharacterized (nobody knows
         whether these are host genes), and without all that te.hmm finds at E <= 1e-3, or shared.hmm: PIF1-like helicases sit in Helitrons as well. Domesticated transposases and other
         proteins that both have are thus no evidence for either side."""
import gzip, os, re, subprocess, sys
D, O, T = sys.argv[1:4]; os.makedirs(O, exist_ok=True)
FILES = ("REXdb_protein_database_viridiplantae_v4.0_plus_metazoa_v3.1.hmm", "GyDB2.hmm", "Yuan_and_Wessler.PNAS.TIR.hmm", "Kapitonov_et_al.GENE.LINE.hmm")
KEEP = re.compile(r"(TPase|RT|INT|GAG|RNaseH|RH|YR|ENDO|ENV|POL|ATPase)(_|$)")
WORDS = re.compile(r"transpos|retrotrans|retrovir|provirus|proviral|\bgag\b|\bpol\b|polyprotein|integrase|reverse transcript|copia|gypsy|\bLINE-?1|\bORF1p|\bERV|syncytin|mobile element|insertion element|helitron|jockey|\bTy[1-5]|^(putative )?uncharacterized|\bPIF[1-9]\b|long form homolog|\bMAIN\b|MAIN-LIKE|MAINTENANCE OF MERISTEMS|centromere (auto)?antigen B|centromere protein B", re.I)
if not os.path.exists(O + "/te.hmm"):
    n = k = 0
    with open(O + "/te.hmm.part", "w") as o, open(O + "/shared.hmm", "w") as sh:
        for f in FILES:
            b = []
            for l in open(f"{D}/{f}"):
                b.append(l)
                if l.startswith("//"):
                    name = next(x for x in b if x.startswith("NAME")).split()[1]; n += 1
                    last = re.split("[:#]", name)[-1]; m = KEEP.match(last) if f.startswith("GyDB") else KEEP.search(last)
                    if m and "aRH" not in last:
                        k += 1; o.writelines(f"NAME  p{k}|{name}\n" if x.startswith("NAME") else x for x in b)
                    else: sh.writelines(b)
                    b = []
    os.replace(O + "/te.hmm.part", O + "/te.hmm"); print(f"{k} of {n} profiles kept")
if not os.path.exists(O + "/host.fa"):
    P = []; c = [0, 0, 0]
    with gzip.open(D + "/uniprot_sprot.fasta.gz", "rt") as f:
        for l in f:
            if l[0] == ">":
                w = l[1:].split(" ", 1); d = w[1].split(" OS=")[0]; s = re.search(" OS=(.*?) OX=", l)[1]
                ok = 0 if re.search("virus|phage|viroid", s, re.I) else 1 if WORDS.search(d) else 2; c[ok] += 1
                P.append((w[0], d, s, [])) if ok == 2 else None
            elif ok == 2: P[-1][3].append(l.strip())
    with open(O + "/p.fa", "w") as o:
        for n, _, _, s in P: o.write(f">{n}\n{''.join(s)}\n")
    bad = set()
    for h in ("te", "shared"):
        subprocess.run(["hmmsearch", "--cpu", T, "--noali", "-E", "1e-3", "--tblout", O + "/p.tbl", "-o", "/dev/null", f"{O}/{h}.hmm", O + "/p.fa"], check=True)
        bad |= {l.split()[0] for l in open(O + "/p.tbl") if l[0] != "#"}
    with open(O + "/host.fa.part", "w") as o:
        for n, d, s, q in P:
            if n not in bad: o.write(f">{n} {d} [{s}]\n{''.join(q)}\n")
    os.replace(O + "/host.fa.part", O + "/host.fa"); os.remove(O + "/p.fa"); os.remove(O + "/p.tbl")
    print(f"Swiss-Prot: {sum(c)} proteins; {c[0]} of viruses, {c[1]} by name and {len(bad)} by profile left out; {len(P) - len(bad)} host proteins")

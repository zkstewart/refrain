"""What extend_profiles.py and holdout_profiles.py share."""
import re, subprocess as sp
from collections import Counter
def fasta(f):
    n, s = None, []
    for l in open(f):
        if l[0] == '>':
            if n: yield n, ''.join(s)
            n, s = l[1:].rstrip('\n'), []
        else: s.append(l.strip())
    if n: yield n, ''.join(s)
def run(*c): sp.run(c, check=True, stdout=sp.DEVNULL, stderr=sp.DEVNULL)
KNUCKLE = re.compile(r'.{2}C.{2}C.{3,4}[GHA]?H.{4}C.{2}')
def build(name, S, d):
    """Align the sequences S (id -> residues) and write the profile `d`.hmm; False if they have too little in common."""
    # zinc knuckles are found in many RNA-binding proteins of the host
    open(d + '.fa', 'w').write(''.join(f'>{k}\n' + KNUCKLE.sub(lambda m: 'X' * len(m.group()), S[k]) + '\n' for k in sorted(S)))
    a = sp.run(['mafft', '--auto', '--amino', '--anysymbol', '--thread', '1', d + '.fa'], check=True, capture_output=True, text=True).stdout
    open(d + '.afa', 'w').write(a); A = list(fasta(d + '.afa'))
    ok = [x for x in range(len(A[0][1])) if sum(s[x] != '-' for _, s in A) >= 0.5 * len(A)]
    if len(ok) < 50: return False
    a, z = 0, len(ok)
    if z > 300:                                 # the best conserved 300 columns of long ones
        q = [max(Counter(s[x] for _, s in A if s[x] != '-').values()) / len(A) for x in ok]; best = max(range(z - 299), key=lambda i: sum(q[i:i + 300])); a, z = best, best + 300
    A = [(n, s[ok[a]:ok[z - 1] + 1]) for n, s in A]; A = [(n, s) for n, s in A if len(s.replace('-', '')) > 0.3 * (z - a)]
    if len(A) < 4: return False
    open(d + '.afa', 'w').write(''.join(f'>{n}\n{s}\n' for n, s in A))
    run('hmmbuild', '--amino', '--cpu', '1', '--symfrac', '0.6', '-n', name, d + '.hmm', d + '.afa'); run('rm', d + '.fa', d + '.afa')
    return True

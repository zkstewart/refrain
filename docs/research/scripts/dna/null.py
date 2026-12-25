# analytic + Monte Carlo null rates of structural patterns in iid sequence
import random,math,re
from math import comb
def ptir(L,mm,pm): return sum(comb(L,i)*(1-pm)**i*pm**(L-i) for i in range(mm+1))
for at in(.5,.65,.75):
    a=at/2;g=(1-at)/2; pm=2*a*a+2*g*g
    pTA=(a*a)**2; p3=(2*a**3)*(a**3)  # TWA... both TTA/TAA same
    pany=lambda k:pm**k
    W=750
    base=W
    for L,mm in((10,1),(12,2),(14,2),(20,4)):
        r=ptir(L,mm,pm)*W
        print(f"AT={at} TIR {L}bp <= {mm}mm: pairs/bp={r:.2e}; per 300Mb raw={r*3e8:.3g}; with TA/TWA/TTAA/8bp<=1mm/9bp<=1mm TSD: {r*3e8*(pTA+p3+a**8+ptir(8,1,pm)+ptir(9,1,pm)):.3g}")
    print('   per-copy chance TSD: TA %.2e  TTA/TAA %.2e TTAA %.2e 5bp %.2e 8bp<=1mm %.2e 9bp<=1mm %.2e'%(pTA,p3,a**8,pm**5,ptir(8,1,pm),ptir(9,1,pm)))
    # Helitron: CTRR(+T) density and TC(+A before)
    print('   CTRRT per Mb both strands: %.0f ; ATC per Mb: %.0f'%(2e6*g*a*(a+g)**2*a, 2e6*a*a*g))
# hairpin null MC: HELIANO style stem5-15? loop<=7 spacer<=15 CTRR
random.seed(2)
comp=dict(zip('ACGT','TGCA'))
def haspin(s,e,minstem,gc):
    for d in range(3,16):
        r=e-d
        for loop in range(2,8):
            if r-2*minstem-loop<0: continue
            ra=s[r-minstem:r]; la=s[r-2*minstem-loop:r-minstem-loop]
            if all(comp[x]==y for x,y in zip(la,reversed(ra))) and sum(c in'GC' for c in la)>=gc: return True
    return False
for at in(.5,.65):
    n=2000000; s=''.join(random.choices('ACGT',[at/2,(1-at)/2,(1-at)/2,at/2],k=n))
    c=[m.start() for m in re.finditer('(?=CT[AG][AG]T)',s)]
    for ms,gc in((5,0),(6,3),(7,5),(8,5)):
        h=sum(haspin(s,e,ms,gc) for e in c if e>60)
        print(f'AT={at} CTRRT n/Mb/strand={len(c)/2:.0f} hairpin stem>={ms} perfect GC>={gc}: frac={h/len(c):.4f} -> per 300Mb both strands {h/2*300*2:.0f}')

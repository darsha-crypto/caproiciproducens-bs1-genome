import mappy as mp, sys, re, collections
ref, qry = sys.argv[1], sys.argv[2]
a = mp.Aligner(ref, preset='asm5', extra_flags=0x4000)  # eqx not needed; use cs
refl = {n: len(s) for n, s, _ in mp.fastx_read(ref)}
cov = {n: bytearray(L) for n, L in refl.items()}
snp = ins = dele = 0; indel_bp = 0; homo = 0; aligned = 0; qtot = 0; qaln = 0; nm = 0; blen = 0
refseq = {n: s for n, s, _ in mp.fastx_read(ref)}
for qn, qs, _ in mp.fastx_read(qry):
    qtot += len(qs)
    hits = [h for h in a.map(qs, cs=True) if h.is_primary]
    for h in hits:
        if h.mapq < 5: continue
        qaln += h.q_en - h.q_st
        for i in range(h.r_st, h.r_en): cov[h.ctg][i] = 1
        nm += h.NM; blen += h.blen
        pos = h.r_st
        for op, val in re.findall(r'([:*+\-])([0-9]+|[a-z]+)', h.cs):
            if op == ':': pos += int(val)
            elif op == '*': snp += 1; pos += 1
            elif op == '+':
                ins += 1; indel_bp += len(val)
                ctx = refseq[h.ctg][max(0,pos-3):pos+3].upper()
                if len(set(val.upper())) == 1 and val.upper()[0]*3 in (refseq[h.ctg][pos:pos+3].upper(), refseq[h.ctg][max(0,pos-3):pos].upper()): homo += 1
            elif op == '-':
                dele += 1; indel_bp += len(val)
                if len(set(val.upper())) == 1 and (val.upper()[0]*2 in refseq[h.ctg][pos+len(val):pos+len(val)+2].upper() or val.upper()[0]*2 in refseq[h.ctg][max(0,pos-2):pos].upper()): homo += 1
                pos += len(val)
rc = sum(sum(v) for v in cov.values()); rt = sum(refl.values())
print(f"ref {ref} {rt} bp in {len(refl)} seqs; query {qry} {qtot} bp")
print(f"ref covered {rc} bp ({100*rc/rt:.3f}%); query aligned {qaln} bp ({100*qaln/qtot:.3f}%)")
print(f"SNPs {snp}; insertions {ins}; deletions {dele}; indel bp {indel_bp}; homopolymer indels {homo}; identity {100*(1-nm/max(blen,1)):.4f}%")
for n,v in cov.items():
    unc=[]; i=0; L=len(v)
    while i<L:
        if v[i]==0:
            j=i
            while j<L and v[j]==0: j+=1
            if j-i>=500: unc.append((i,j))
            i=j
        else: i+=1
    print(n, refl[n], 'uncovered >=500bp:', [(s,e,e-s) for s,e in unc][:20])

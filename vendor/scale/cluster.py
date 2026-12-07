"""Küme kuralı. v1.1: yerel SW (BLOSUM62, -11/-1); kimlik>=0.30 ve kapsama>=0.50 -> aynı küme; single linkage.
v2.2 (max_e verilirse): ek olarak çift başına E-değeri <= max_e (Karlin-Altschul, BLOSUM62 11/1: lambda=0.267, K=0.041).
Gerekçe: büyük havuzlarda kısa alanlar şans eseri %30 kimliğe ulaşıp tüm kümeleri tek zincire bağlıyordu."""
import itertools, math
from joblib import Parallel, delayed
from Bio.Align import PairwiseAligner, substitution_matrices

LAMBDA, KPAR = 0.267, 0.041


def sw_hit(a, b, max_e=None):
    al = PairwiseAligner(); al.mode = "local"; al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -11; al.extend_gap_score = -1
    aln = al.align(a, b)[0]
    ident = n = 0
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        for k in range(e1 - s1):
            n += 1; ident += a[s1 + k] == b[s2 + k]
    if not (bool(n) and ident / n >= 0.30 and n / min(len(a), len(b)) >= 0.50):
        return False
    if max_e is not None:
        bits = (LAMBDA * aln.score - math.log(KPAR)) / math.log(2)
        e = len(a) * len(b) * 2.0 ** (-bits)
        return e <= max_e
    return True


def cluster(seqs, n_jobs=24, max_e=None):
    """seqs: {id: dizi}. Dönüş: {id: küme_etiketi(int)}."""
    ids = sorted(seqs)
    pairs = list(itertools.combinations(ids, 2))
    hits = Parallel(n_jobs=n_jobs)(delayed(sw_hit)(seqs[a], seqs[b], max_e) for a, b in pairs)
    parent = {i: i for i in ids}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for (a, b), h in zip(pairs, hits):
        if h: parent[find(a)] = find(b)
    roots = {r: k for k, r in enumerate(sorted({find(i) for i in ids}))}
    return {i: roots[find(i)] for i in ids}

"""Classify the balanced order-15 core graphs via their complements, SRG(15,6,1,3)."""
from itertools import combinations, permutations, product


def cubic_graphs(neighbors, i=0):
    """Generate all 3-regular labelled graphs on eight vertices by successive rows."""
    if i == 8:
        yield neighbors
        return
    deficit = 3 - neighbors[i].bit_count()
    available = [j for j in range(i+1, 8) if neighbors[j].bit_count() < 3]
    for chosen in combinations(available, deficit):
        ns = neighbors.copy()
        for j in chosen:
            ns[i] |= 1 << j
            ns[j] |= 1 << i
        yield from cubic_graphs(ns, i+1)


def adj(words, cubic):
    rows = [sum(1 << i for i in range(1,7))]
    for j in range(6):
        pair, bit = divmod(j,2)
        rows.append(1 | (1 << (1 + (j^1))) |
                    sum(1 << (7+i) for i,w in enumerate(words) if w>>pair&1 == bit))
    for i,w in enumerate(words):
        rows.append((cubic[i]<<7) | sum(1 << (1+2*k+(w>>k&1)) for k in range(3)))
    return rows


def is_srg(rows):
    return all(r.bit_count()==6 and all((r & rows[j]).bit_count() == (1 if r>>j&1 else 3)
                                       for j in range(i)) for i,r in enumerate(rows))


def model():
    edges = list(combinations(range(6),2))
    return [sum(1<<j for j,b in enumerate(edges) if set(a).isdisjoint(b)) for a in edges]


def equiv_to_model(rows):
    # Send root 0 to edge 01 in the disjointness graph of the edges of K6.
    # Determine the images of its six neighbors before trying the eight remaining vertices.
    target = model()
    neighbor_images = [i for i in range(15) if target[0]>>i&1]
    for perm in permutations(neighbor_images):
        image=[0]+list(perm)
        def matches(i,j):
            return all((rows[i]>>k&1) == (target[j]>>l&1) for k,l in enumerate(image[:i]))
        if any(not matches(i,image[i]) for i in range(1,7)):
            continue
        def finish():
            i=len(image)
            if i==15:
                return True
            for j in range(15):
                if j not in image and matches(i,j):
                    image.append(j)
                    if finish(): return True
                    image.pop()
            return False
        if finish(): return True
    return False


def main():
    catalog=list(cubic_graphs([0]*8))
    assert len(catalog)==19355
    for t in range(3):
        words=[w for w in range(8) for _ in range(t if w.bit_count()%2==0 else 2-t)]
        hit=0
        for c in catalog:
            g=adj(words,c)
            if is_srg(g):
                assert equiv_to_model(g)
                hit+=1
        assert hit == (8, 0, 8)[t]
        print("even-word multiplicity",t,"valid labelled completions",hit)
    # The p=3 valuation of det H_15 is odd. The normalized H-adjoint
    # obstruction for two identical halves is (-1,det(2H))_3.
    det_half=17 * (12**9) * (20**5)
    q=2**15*det_half
    val=0
    while q%3==0:
        q//=3
        val+=1
    assert val==9
    print("3-adic valuation",val,"Hilbert obstruction",-1)


if __name__ == "__main__":
    main()

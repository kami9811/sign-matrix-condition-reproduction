"""Rebuild the order-242 witness and compare both complete integer Grams.

The two support masks encode x + 11*y at x + y*i, i^2 = -1 in F_121.
Compute its quadratic character from the norm x^2 + y^2 in F_11.
This check does not use the additive-autocorrelation implementation.
"""
import numpy as np

def main():
    p = 11
    q = p*p
    masks = (2252373463663924168866169394781028352,
             2119255871956429575868265330008319428)
    points = np.arange(q, dtype=np.int64)
    diffs = (points[None, :] % p - points[:, None] % p) % p
    dy = (points[None, :] // p - points[:, None] // p) % p
    index = diffs + p*dy
    blocks = [np.array([1-2*((mask >> i) & 1) for i in range(q)],
                       dtype=np.int64)[index] for mask in masks]
    a, b = blocks
    x = np.block([[a, b], [-b.T, a.T]])
    assert x.shape == (242, 242) and np.isin(x, (-1, 1)).all()
    norm = (diffs**2 + dy**2) % p
    residues = [(j*j) % p for j in range(1,p)]
    s = np.where(norm == 0, 0, np.where(np.isin(norm,residues),1,-1))
    identity = np.eye(q,dtype=np.int64)
    assert np.all(s.sum(axis=1)==0) and np.trace(s)==0
    assert np.array_equal(s@s, q*identity-np.ones_like(identity))
    block = 2*(q*identity+s)
    zero = np.zeros_like(block)
    target = np.block([[block,zero],[zero,block]])
    assert np.array_equal(x@x.T,target) and np.array_equal(x.T@x,target)
    print("Order 242: both full integer Grams match (58564 entries per axis);"
          " Gram extrema 220 and 264; squared condition 6/5.")

if __name__ == '__main__':
    main()

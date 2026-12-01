#include "gtools.h"

int prune_induced_square(graph *g, int n, int maxn)
{
    (void)maxn;
    int added = n - 1;
    for (int opposite = 0; opposite < added; ++opposite) {
        if (ISELEMENT(&g[added], opposite)) continue;
        set common = g[added] & g[opposite];
        while (common) {
            int first = FIRSTBITNZ(common);
            DELELEMENT(&common, first);
            if (common & ~g[first]) return 1;
        }
    }
    return 0;
}

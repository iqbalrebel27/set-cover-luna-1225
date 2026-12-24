import math
import os
import sys
sys.setrecursionlimit(10000)



def solve_one(U, raw_masks):
    full = (1 << U) - 1
    union = 0
    for m in raw_masks:
        union |= m
    if union >> U & 1:
        masks = [m >> 1 for m in raw_masks]
        union >>= 1
    elif union & 1:
        masks = raw_masks
    else:
        return -1
    if union != full:
        return -1
    # dedupe, drop empty
    uniq = list(set(masks))
    if 0 in uniq:
        uniq.remove(0)
    if full in uniq:
        return 1
    # Renumber elements by frequency ascending. Then the lowest set bit
    # of any uncovered mask is a rarest (MRV) element, and greedy packing
    # in index order is a short while-loop over packed elements only.
    freq0 = [0] * U
    for m in uniq:
        mm = m
        while mm:
            b = mm & -mm
            freq0[b.bit_length() - 1] += 1
            mm ^= b
    order = sorted(range(U), key=lambda e: freq0[e])
    newbit = [0] * U
    for new, old in enumerate(order):
        newbit[old] = 1 << new
    pmasks = []
    for m in uniq:
        nm = 0
        mm = m
        while mm:
            b = mm & -mm
            nm |= newbit[b.bit_length() - 1]
            mm ^= b
        pmasks.append(nm)
    # Drop dominated sets: size-descending, a set is useless if a kept
    # set is a superset of it. Only kept sets containing its rarest
    # element (lowest set bit after renumbering) can dominate it.
    pmasks = sorted(pmasks, key=int.bit_count, reverse=True)
    kept = []
    kept_by_el = [[] for _ in range(U)]
    for m in pmasks:
        rare = (m & -m).bit_length() - 1
        dominated = False
        for k in kept_by_el[rare]:
            if m & ~k == 0:
                dominated = True
                break
        if not dominated:
            kept.append(m)
            mm = m
            while mm:
                b = mm & -mm
                kept_by_el[b.bit_length() - 1].append(m)
                mm ^= b
    masks = kept
    M = len(masks)
    maxsize = masks[0].bit_count()
    # cover[e]: masks containing e, size-descending (masks already sorted)
    cover = [[] for _ in range(U)]
    cover_idx = [[] for _ in range(U)]
    for i, m in enumerate(masks):
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            cover[e].append(m)
            cover_idx[e].append(i)
            mm ^= b
    # incompat[e]: every element sharing a set with e (packing bound)
    incompat = [0] * U
    for e in range(U):
        u = 0
        for m in cover[e]:
            u |= m
        incompat[e] = u

    # ---- lower bounds at root ----
    lb = -(-U // maxsize)
    # packing: elements no two of which share a set each need their own set
    r = full
    cnt = 0
    while r:
        cnt += 1
        r &= ~incompat[(r & -r).bit_length() - 1]
    if cnt > lb:
        lb = cnt
    # dual-ascent fractional packing: weights w_e >= 0 with every set's
    # weight sum <= 1, so ceil(sum w) lower-bounds any cover
    ss = [0.0] * M
    wsum = 0.0
    for e in range(U):
        delta = 1.0
        for i in cover_idx[e]:
            s = 1.0 - ss[i]
            if s < delta:
                delta = s
        if delta > 1e-12:
            wsum += delta
            for i in cover_idx[e]:
                ss[i] += delta
    wlb = math.ceil(wsum - 1e-7)
    if wlb > lb:
        lb = wlb

    # ---- greedy upper bound, then redundancy removal ----
    rem = full
    used = []
    while rem:
        bm = 0
        bg = -1
        for m in masks:
            g = (m & rem).bit_count()
            if g > bg:
                bg = g
                bm = m
        used.append(bm)
        rem &= ~bm
    best = len(used)
    covered_by = [0] * U
    for m in used:
        mm = m
        while mm:
            b = mm & -mm
            covered_by[b.bit_length() - 1] += 1
            mm ^= b
    for m in used:
        mm = m
        ok = True
        while mm:
            b = mm & -mm
            if covered_by[b.bit_length() - 1] < 2:
                ok = False
                break
            mm ^= b
        if ok:
            best -= 1
            mm = m
            while mm:
                b = mm & -mm
                covered_by[b.bit_length() - 1] -= 1
                mm ^= b
    if best == lb:
        return best

    # ---- exact decision search: can rem be covered with k sets? ----
    # Branch on the rarest uncovered element (lowest set bit): every
    # cover uses at least one set containing it. Prune by packing bound,
    # by capacity (popcount > k * maxsize), and by memo of failed masks.
    memo = {}
    inc_by_bit = {1 << e: incompat[e] for e in range(U)}

    def dfs(rem, k):
        if not rem:
            return True
        if k == 0:
            return False
        if rem.bit_count() > k * maxsize:
            memo[rem] = k
            return False
        if memo.get(rem, -1) >= k:
            return False
        r = rem
        cnt = 0
        while r:
            cnt += 1
            if cnt > k:
                memo[rem] = k
                return False
            r &= ~inc_by_bit[r & -r]
        cands = cover[(rem & -rem).bit_length() - 1]
        if k == 1:
            for m in cands:
                if m & rem == rem:
                    return True
            memo[rem] = k
            return False
        for m in cands:
            if dfs(rem & ~m, k - 1):
                return True
        memo[rem] = k
        return False

    # Descending from the greedy bound: feasible searches are cheap,
    # and the final infeasible proof at optimum-1 reuses the memo.
    k = best - 1
    while k >= lb:
        if dfs(full, k):
            best = k
            k -= 1
        else:
            break
    return best


def solve_bytes(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    pos = 1
    out = []
    n = len(nums)
    for _ in range(t):
        if pos >= n:
            break
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            m = 0
            for _ in range(k):
                m |= 1 << nums[pos]
                pos += 1
            masks.append(m)
        out.append(str(solve_one(U, masks)))
    return ("\n".join(out) + "\n").encode()


def main():
    done = False
    try:
        names = sorted(os.listdir("/input"))
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            with open("/input/" + name, "rb") as f:
                data = f.read()
            res = solve_bytes(data)
            try:
                os.makedirs("/output", exist_ok=True)
            except OSError:
                pass
            with open("/output/" + name[:-3] + ".out", "wb") as f:
                f.write(res)
            done = True
    if not done:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve_bytes(data))


if __name__ == "__main__":
    main()

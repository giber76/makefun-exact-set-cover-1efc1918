import os
import sys


def solve_one(U, masks):
    full = (1 << U) - 1
    union = 0
    for s in masks:
        union |= s
    if union != full:
        return -1

    # Dedupe, drop empty sets, sort by size descending, then drop any set
    # that is a subset of a larger kept set (it can always be swapped for
    # the larger one without hurting a cover).
    masks = sorted({s for s in masks if s}, key=lambda s: -s.bit_count())
    kept = []
    for s in masks:
        dominated = False
        for kk in kept:
            if s | kk == kk:
                dominated = True
                break
        if not dominated:
            kept.append(s)
    masks = tuple(kept)
    maxsize = masks[0].bit_count()

    # elem_idx[e]: indices of sets containing e.
    # conflict[e]: union of all sets containing e (for the packing bound).
    elem_idx = [[] for _ in range(U)]
    conflict = [0] * U
    for idx, s in enumerate(masks):
        m = s
        while m:
            b = m & -m
            e = b.bit_length() - 1
            m ^= b
            elem_idx[e].append(idx)
            conflict[e] |= s

    # Tier masks by element degree, rarest first, for branch-element choice.
    degs = [len(x) for x in elem_idx]
    tiers = []
    tier_mask = 0
    for e in sorted(range(U), key=lambda e: degs[e]):
        tier_mask |= 1 << e
        if not tiers or tiers[-1][0] != degs[e]:
            tiers.append([degs[e], tier_mask])
        else:
            tiers[-1][1] = tier_mask
    tiers = tuple(t[1] for t in tiers)

    # Root lower bound: fewest largest sets whose sizes reach U, and a
    # packing bound (elements pairwise sharing no set each need their own).
    lb = 0
    acc = 0
    sizes = [s.bit_count() for s in masks]
    while acc < U:
        acc += sizes[lb]
        lb += 1
    rem = full
    p = 0
    while rem:
        e = (rem & -rem).bit_length() - 1
        p += 1
        rem &= ~conflict[e]
    if p > lb:
        lb = p

    memo = {}
    memo_get = memo.get

    # Iterative-deepening decision search: can `unc` be covered by k sets?
    def dfs(unc, k):
        if not unc:
            return True
        pop = unc.bit_count()
        if pop > k * maxsize:
            return False
        if memo_get(unc, -1) >= k:
            return False

        gains = [(s & unc).bit_count() for s in masks]
        mg = max(gains)
        if mg == pop:
            return True
        if k == 1:
            memo[unc] = k
            return False

        # Sum of the k largest gains must reach pop. Counting sort over
        # gain values (bytes.count is a C scan) also gives the smallest
        # gain in the top k, hence the minimum gain any set in a k-cover
        # must have: pop minus the sum of the other k-1 largest gains.
        gb = bytes(gains)
        need = k
        topk = 0
        last = 0
        v = mg
        while need > 0 and v > 0:
            c = gb.count(v)
            if c:
                take = c if c < need else need
                topk += take * v
                last = v
                need -= take
            v -= 1
        if topk < pop:
            memo[unc] = k
            return False
        thresh = pop - topk + (last if need == 0 else 0)

        # Only sets with gain >= thresh can belong to a k-cover. Among
        # those, count (capped at 4, in parallel bitmasks) how many cover
        # each element: an uncovered element covered by none prunes the
        # node, and one covered by 1-3 sets is a strong branch element.
        once = 0
        twice = 0
        thrice = 0
        fourice = 0
        for s, g in zip(masks, gains):
            if g >= thresh:
                fourice |= thrice & s
                thrice |= twice & s
                twice |= once & s
                once |= s
        if once & unc != unc:
            memo[unc] = k
            return False

        # Packing bound, preferring elements covered by few filtered sets
        # (their conflict unions tend to be smaller, so the packing grows).
        rem = unc
        p = 0
        while rem:
            x = rem & ~twice
            if not x:
                x = rem & ~thrice
            if not x:
                x = rem & ~fourice
            if not x:
                x = rem
            e = (x & -x).bit_length() - 1
            p += 1
            if p > k:
                memo[unc] = k
                return False
            rem &= ~conflict[e]

        # Branch element: covered by 1, else 2, else 3 filtered sets,
        # else the rarest (static degree) uncovered element.
        e = -1
        c1 = unc & ~twice
        if c1:
            e = (c1 & -c1).bit_length() - 1
        else:
            c2 = unc & twice & ~thrice
            if c2:
                e = (c2 & -c2).bit_length() - 1
            else:
                c3 = unc & thrice & ~fourice
                if c3:
                    e = (c3 & -c3).bit_length() - 1
        if e < 0:
            for tm in tiers:
                x = unc & tm
                if x:
                    e = (x & -x).bit_length() - 1
                    break

        cands = [(-gains[idx], idx) for idx in elem_idx[e]
                 if gains[idx] >= thresh]
        cands.sort()
        seen = []
        for _negg, idx in cands:
            s = masks[idx]
            g = s & unc
            dominated = False
            for t in seen:
                if g | t == t:
                    dominated = True
                    break
            if dominated:
                continue
            seen.append(g)
            if dfs(unc & ~s, k - 1):
                return True
        if k > memo_get(unc, -1):
            memo[unc] = k
        return False

    k = lb
    while True:
        if dfs(full, k):
            return k
        k += 1


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    i = 1
    out = []
    for _ in range(nums[0]):
        U = nums[i]
        M = nums[i + 1]
        i += 2
        masks = []
        for _ in range(M):
            k = nums[i]
            i += 1
            mask = 0
            for e in nums[i:i + k]:
                mask |= 1 << e
            i += k
            masks.append(mask)
        out.append(str(solve_one(U, masks)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    in_name = None
    for name in names:
        if name.endswith(".in"):
            in_name = name
            break
    if in_name is None:
        # Local use: read the batch from standard input.
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, in_name), "rb") as f:
        data = f.read()
    result = solve(data)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, in_name[:-3] + ".out"), "wb") as f:
        f.write(result)


if __name__ == "__main__":
    main()

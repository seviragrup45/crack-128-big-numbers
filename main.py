import os
import sys
from math import gcd, isqrt

# Primes below 1000, grouped so each group's product fits in 62 bits.
# Trial division then costs one gcd per group instead of one modulo per
# prime; only a group whose gcd exceeds 1 is scanned prime by prime.
def _groups():
    sieve = bytearray(b"\x01") * 1000
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 32):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    groups = []
    prod = 1
    grp = []
    for p in range(2, 1000):
        if sieve[p]:
            if prod * p >= 1 << 62:
                groups.append((prod, grp))
                prod = p
                grp = [p]
            else:
                prod *= p
                grp.append(p)
    groups.append((prod, grp))
    return groups

GROUPS = _groups()


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64 (tiered proven base sets)."""
    if n < 4759123141:
        bases = (2, 7, 61)          # proven below 4,759,123,141
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)    # proven below 2,152,302,898,747
    else:
        # Proven for all n < 2**64.
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


# lcm(1..10000) in hex, parsed lazily on first use.  Pollard's p-1 method
# with this exponent finds a prime factor p whenever p-1 is 10000-smooth;
# the exponentiation itself runs in C via built-in pow.
_E_HEX = "4d9664994a8f9f324be1231dd4f96dc8976d474492835255de199f3eb79d12f6b0d871ffe5022baebff916e1e31662a3960ec169aaaab712ec36ea46a5b0bcd5788295b827c1899f74a173401360e72749d17afebad030f4962f52b613c562806589bc7b3cae4377baef8802e2d7515db0cd28c92881b180918f1c180d1fbf67e0361538bcc6d0f6de6d6fa0188ff587a2ac693e71f5fcd4400f5e63f25c47bba83ddc0bb0582f4e42dc5518e563e992ebcd44d73568d3d307c130c3fdfbe1ff76c34183bed7ec65a7f457596a25de102335c50c1efac434fde5cb9e31769ada60b222682e0c2fbfe1c2ceafb812778c65db00ec044cbb091cd31352868f118ab3e09897491bbef1e83ea95a73bbbbb2ed92f375cc1f40f91da44a9631a1fbee20a002405feff8c1e32990aec0a1729f5a01ce00005bcf200dd09eac0377e3c6aa032f32349ad45fcf9c8c2b4f5999229c70621d7f3de514677b40d7fe84de9d94cd6dc18395facfbd77dc65fbf902435cfc8b989de732396b7b9677fbf686a56de9ce7dd8f2d7be80854c3e22315d2302b66f4aca9a112492b0d358823411bf8560837b17e5518b0df52b971f418571129dcf25810f3d788500cd6afe3c419fac276efd98215a1d24fcb38254f152d5fa2c352812d809f4fce220f6b0d783bb006fc5967a7d1918e6b537d715344974440dfeaa4c36e2209fa55f44d2c06ba76a6acba4f7441f5663d394260f6f9818954a7cbdff730a49430bd77608cbb6e95fecf4638beee30ef17adbe07dd6c2d2944e9144af7f116c143d14d6a7c0660524a427eb69d6199dd1ad6d46760d0e8e53cc5d721f49c0b27d3366a528fcf50d0f239719466ca13340958ad0994393973d09c4c41c4b85bb9173423997ae822cef85efb961c4e54b4f88eb660b0ed74b618f18586e068c6c914df35a9b6290bfd0551b696421a01e51cf1de13322aa273fb8a1499f40ca3dc2ffe81e9ee49c13e8f5f412ad460daaa91946e121e91f4b2152bc12c12215adcc1fdef4ac3fce332a5173ed69e9eea737e31ef52cc1c2814c3abd5d5c62a0eaf25c9d8146cb2251f6e41f77350dcd5399df3a87d17f5561bb5d83ffb6d58736f5dc668a6e905e520bb69d4f9bbe4de51879336fd4ee87de6927a4bb9ea48dc5656f5b73db9ab8c6d1737d78a35c940fdd019e1cf09ba00ecb842afc6cc685c229d5ba4150031eba08a0853ee8dc8c366e6c2acc1be18fbcc12085750586708e5efecf547a549da70556638ba2c025197100cdb50229429512e8212776e86df6edc4f8264406ebf5a6c86bc4d58dd01ed39f1fe04f81498416cef9cb6bff93f1fc11c67b67578d24fa7205eb1a59a103c8205eb59f76aed9fc4a96334448e692b96afff7f5c2575e5176c4b682b5b21696d0bb5a50f5d327ab29f66aad0036aa8d5d4db2cbbdee86b07e4a3c8d79170ceba9797d2db7d6e826aa8685a391b0256c856ed1306fed6a23cfb3306c075f8a2a1b68cef8d081a6bacc10367922ae77a59ba7577935a3753e6025054f598d605f12e449b2bb5b5cd53c3e4dda2f492cbc09641151be47bcc0046555cf3d48b3b201d394ef714f15406969d0653c0a1dd6cf246c1287a9e97461975bf7d0052174248f2bd243ef2e5a757d463597578f0a2dd03a0e68a9e9b43da75b45d58f075a2eaa3781e1fb6d5c0896f841759158feb15c85e5e65767c1409f030baff93565d31ea3c896f40a01636035853149070688ec1e7832cd37d8868fc98d6018bbd13e6091140d142e23019351d5fb3d14cf6320948f7003ac4e92a9d5668dc2fef6a0d3585e0371e0fb19d6e78ce321debe1031a701a01f754f8b965e204564835c15dda6fb0e26e50ce87b439e59580fe0514e0f9164011ae43c81ab53b0e52c9d06d97dbc420c6efd3c0f0df34a029cf3ef764c76a5404595708167c4c9f664746d59323eb207d656e38e9b797dc3d2ad4f281c2a297f554e3c190fb54ea516a5bbe01aca0bebaf9362f0aad9ad5724eb27054295b3bc69028a4ec4e44fa087650976ac7454e50617705270744ba29843e273c03257ffcd8035955b7e2eb9aa35544e026cf05b2c18ed1027c268558e5ce3e99abd04ce832800e40129a8b8f3887ab7e151bbcedc6743b56d906138fdbc46c92659222f06b8e07fd32ea05e57d4af462eb482bc6722bde5630f1e10f897a5d5c880cbbbddedf0b0ae95e412dded8fe3a5baef1920a3354298a0f800d7ae261363454ffbe07c27672dfc7beecd7a05e716b70a3eb97327064841b7b485bbc57f54a83bcf1b383717d84320941bff9b7a9a7247e2103b79cf617d80337667f1f8f46368ae488d76ccfa0dc76dce39cc51ee4f2ede5eb3e5a1b542dc5ea4a98cd6c9b7bec58a72852b040fd2498f69717d469d0c06ffba930e6fbe96b1819be2d985d453bc759d5095f754572d23aaee41087c0a1e8c1a7f56c0168049ed735a4260c708135fff6b58c3cfeb724ff97d03fe10480609b314072b39ce890c5a62dfa504069fac3b70e1ffa01699478717b8792000"
_E = None


def _pm1(n):
    global _E
    if _E is None:
        _E = int(_E_HEX, 16)
    g = gcd(pow(2, _E, n) - 1, n)
    return g if 1 < g < n else 0


def pollard(n):
    """Return a nontrivial factor of composite n.

    Cheap Fermat probe first (close factors), then Brent's Pollard rho
    with the difference product accumulated 16 steps at a time before
    reducing mod n and taking a gcd.  If rho has run past r = 2048
    without success the smaller factor is probably large, so one
    Pollard p-1 shot (C-speed pow) is tried before rho resumes.
    """
    if n > 1 << 40:
        a = isqrt(n)
        if a * a < n:
            a += 1
        b2 = a * a - n
        for _ in range(24):
            r = isqrt(b2)
            if r * r == b2 and r:
                return a - r
            b2 += a + a + 1
            a += 1
    attempt = 0
    pm1_done = False
    while True:
        attempt += 1
        y = attempt + 1
        c = attempt
        g = 1
        r = 1
        q = 1
        ys = y
        x = y
        while g == 1:
            if r > 2048 and not pm1_done:
                pm1_done = True
                d = _pm1(n)
                if d:
                    return d
            x = y
            i = r
            while i >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i -= 4
            while i:
                y = (y * y + c) % n
                i -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 16:
                    lim = 16
                if lim == 16:
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                else:
                    for _ in range(lim):
                        y = (y * y + c) % n
                        q *= x - y
                q %= n
                g = gcd(q, n)
                k += 16
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Polynomial failed for this n; retry with the next c (deterministic).


def factor(n, cache):
    hit = cache.get(n)
    if hit is not None:
        return hit
    out = []
    m = n
    for prod, grp in GROUPS:
        if grp[0] * grp[0] > m:
            break
        if gcd(m, prod) > 1:
            for p in grp:
                if p * p > m:
                    break
                while m % p == 0:
                    out.append(p)
                    m //= p
            if m == 1:
                break
    if m > 1:
        stack = [m]
        while stack:
            v = stack.pop()
            if v == 1:
                continue
            r = isqrt(v)
            if r * r == v:
                stack.append(r)
                stack.append(r)
                continue
            if is_prime(v):
                out.append(v)
            else:
                d = pollard(v)
                stack.append(d)
                stack.append(v // d)
        out.sort()
    cache[n] = out
    return out


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1:1 + count]:
        lines.append(" ".join(map(str, factor(x, cache))))
    return "\n".join(lines) + "\n"


def main():
    names = []
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        out_name = name[:-3] + ".out"
        with open("/output/" + out_name, "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
VQF-256 v3 — 18 ölçülü (2×9) GF(257) həndəsi simmetriya-qırma blok şifrəsi, v3.2 (tədqiqat prototipi)
Müəllif: Vaqif Zülfüqarov (Vagif Zulfugarov). VQF-256 v3.2 istinad implementasiyası.

Struktur (hər 18 simvollu blok üçün):
    x  <- P_i + C_{i-1}                         (bloklararası zəncir, mod 257)
    r = 1..ROUNDS:
        x <- R_{n_r}(x)                          (Householder-tipli refleksiya)
        x <- S_r(x)                              (9 ardıcıl kvadratik shear)
        x <- x + k_r                             (raund açarı)
    C_i <- x

Bütün raund parametrləri (n_r, a, b, c, k_r) HMAC-SHA256(K_enc, nonce||i||r||sayğac)
ilə yaradılır. Açar paroldan scrypt ilə törədilir. Bütövlük HMAC-SHA256 tag ilə
(encrypt-then-MAC) yoxlanılır.

XƏBƏRDARLIQ: Bu, müstəqil kriptoanalizdən keçməmiş eksperimental alqoritmdir.
Real məlumatı qorumaq üçün AES-256-GCM kimi standartlardan istifadə edin.
Yalnız Python standart kitabxanası tələb olunur.
"""
import argparse, base64, hashlib, hmac, os, struct, sys, time

P = 257                 # sahə: GF(257)
DIM = 18                # 18 = 2×9 ölçü; blok = 18·log2(257) ≈ 144.1 bit
ROUNDS = 10             # univariant dərəcə 5 raundda doyur (256); çoxdəyişənli həddə ~7; 10 = ehtiyat payı ilə
MAGIC = b"VQF3"
VERSION = 3
PAD_BLOCKS = 4          # uzunluq sızmasını azaltmaq: 4 blok (72 simvol) dəqiqliyinə qədər doldurma
PW_MIN, PW_MAX = 8, 20
CHARSET = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789!@#$%^&*()-_=+[]{};:,.<>?/~"
SCRYPT_N, SCRYPT_R, SCRYPT_P = 2 ** 15, 8, 1


# ---------------------------------------------------------------- parol siyasəti
def password_bits(pw: str) -> float:
    """Parolun maksimum entropiya təxmini: uzunluq × log2(istifadə olunan simvol qrupları)."""
    import math
    pool = 0
    if any(c.islower() for c in pw): pool += 26
    if any(c.isupper() for c in pw): pool += 26
    if any(c.isdigit() for c in pw): pool += 10
    if any(not c.isalnum() for c in pw): pool += 33
    return len(pw) * math.log2(pool) if pool else 0.0


def check_password(pw: str):
    if not PW_MIN <= len(pw) <= PW_MAX:
        raise ValueError(f"Parol {PW_MIN}–{PW_MAX} simvol olmalıdır (indi {len(pw)})")
    return password_bits(pw)


def generate_password(length: int = PW_MAX) -> str:
    """CSPRNG ilə təsadüfi parol: 20 simvol × log2(94) ≈ 131 bit."""
    import secrets
    return "".join(secrets.choice(CHARSET) for _ in range(length))


# ---------------------------------------------------------------- açar törətmə
def derive_keys(password: str, salt: bytes):
    """Paroldan 64 bayt: K_enc (32) + K_mac (32)."""
    km = hashlib.scrypt(password.encode("utf-8"), salt=salt, n=SCRYPT_N,
                        r=SCRYPT_R, p=SCRYPT_P, maxmem=2 ** 26, dklen=64)
    return km[:32], km[32:]


class FieldStream:
    """HMAC-SHA256 əsaslı PRF-dən GF(257) elementlərinin bərabər paylanmış axını."""
    def __init__(self, key: bytes, nonce: bytes, block: int, rnd: int):
        self.key, self.prefix = key, nonce + struct.pack(">QB", block, rnd)
        self.ctr, self.buf = 0, b""

    def _refill(self):
        self.buf += hmac.new(self.key, self.prefix + struct.pack(">I", self.ctr),
                             hashlib.sha256).digest()
        self.ctr += 1

    def elem(self) -> int:
        # 16-bit dəyər; 65535 rədd edilir -> 65535 = 255*257 olduğundan mod 257 bərabər paylanır
        while True:
            if len(self.buf) < 2:
                self._refill()
            v = int.from_bytes(self.buf[:2], "big")
            self.buf = self.buf[2:]
            if v < 65535:
                return v % P


def round_params(k_enc, nonce, block, rnd):
    fs = FieldStream(k_enc, nonce, block, rnd)
    while True:                                  # n·n ≠ 0 şərti
        n = [fs.elem() for _ in range(DIM)]
        nn = sum(v * v for v in n) % P
        if nn:
            break
    shears = [(fs.elem(), fs.elem(), fs.elem()) for _ in range(DIM)]
    k = [fs.elem() for _ in range(DIM)]
    return n, pow(nn, P - 2, P), shears, k


# ---------------------------------------------------------------- əsas çevrilmələr
def reflect(x, n, nn_inv):
    """R_n(x) = x − 2·(n·x)·(n·n)^(-1)·n  (mod 257). Özü-özünün tərsidir."""
    t = 2 * sum(a * b for a, b in zip(n, x)) * nn_inv % P
    return [(xi - t * ni) % P for xi, ni in zip(x, n)]


def shear_fwd(x, shears):
    x = list(x)
    for i, (a, b, c) in enumerate(shears):       # x_i += a·x_j² + b·x_j + c, j=i+1 mod 9
        xj = x[(i + 1) % DIM]
        x[i] = (x[i] + a * xj * xj + b * xj + c) % P
    return x


def shear_inv(x, shears):
    x = list(x)
    for i in reversed(range(DIM)):
        a, b, c = shears[i]
        xj = x[(i + 1) % DIM]
        x[i] = (x[i] - a * xj * xj - b * xj - c) % P
    return x


def block_encrypt(x, params):
    for n, nn_inv, sh, k in params:
        x = reflect(x, n, nn_inv)
        x = shear_fwd(x, sh)
        x = [(a + b) % P for a, b in zip(x, k)]
    return x


def block_decrypt(y, params):
    for n, nn_inv, sh, k in reversed(params):
        y = [(a - b) % P for a, b in zip(y, k)]
        y = shear_inv(y, sh)
        y = reflect(y, n, nn_inv)
    return y


# ---------------------------------------------------------------- kodlaşdırma
def pack9(symbols):
    """0..256 simvollarını 9-bitlik sıx paketə yığır."""
    acc = bits = 0
    out = bytearray()
    for s in symbols:
        acc = (acc << 9) | s
        bits += 9
        while bits >= 8:
            bits -= 8
            out.append((acc >> bits) & 0xFF)
    if bits:
        out.append((acc << (8 - bits)) & 0xFF)
    return bytes(out)


def unpack9(data, count):
    acc = bits = 0
    out = []
    for byte in data:
        acc = (acc << 8) | byte
        bits += 8
        if bits >= 9 and len(out) < count:
            bits -= 9
            out.append((acc >> bits) & 0x1FF)
            acc &= (1 << bits) - 1
    if len(out) != count:
        raise ValueError("Şifrəli məlumat natamamdır")
    return out


def _all_params(k_enc, nonce, nblocks):
    return [[round_params(k_enc, nonce, i, r) for r in range(ROUNDS)] for i in range(nblocks)]


# ---------------------------------------------------------------- şifrələmə / deşifrə
def encrypt(plaintext: bytes, password: str) -> bytes:
    check_password(password)
    salt, nonce = os.urandom(16), os.urandom(16)
    k_enc, k_mac = derive_keys(password, salt)
    syms = list(plaintext) + [256]               # 256 = son markeri
    syms += [0] * (-len(syms) % (DIM * PAD_BLOCKS))
    nb = len(syms) // DIM
    prev = [0] * DIM                             # IV rolunu nonce-dan asılı parametrlər oynayır
    out = []
    for i in range(nb):
        blk = [(a + b) % P for a, b in zip(syms[i * DIM:(i + 1) * DIM], prev)]
        prev = block_encrypt(blk, [round_params(k_enc, nonce, i, r) for r in range(ROUNDS)])
        out += prev
    header = MAGIC + bytes([VERSION]) + salt + nonce + struct.pack(">I", nb)
    body = header + pack9(out)
    tag = hmac.new(k_mac, body, hashlib.sha256).digest()
    return body + tag


def decrypt(blob: bytes, password: str) -> bytes:
    if len(blob) < 41 + 32 or blob[:4] != MAGIC or blob[4] != VERSION:
        raise ValueError("Format tanınmadı (VQF3 v3 gözlənilir)")
    body, tag = blob[:-32], blob[-32:]
    salt, nonce = blob[5:21], blob[21:37]
    nb = struct.unpack(">I", blob[37:41])[0]
    k_enc, k_mac = derive_keys(password, salt)
    if not hmac.compare_digest(hmac.new(k_mac, body, hashlib.sha256).digest(), tag):
        raise ValueError("Doğrulama uğursuz: parol səhvdir və ya məlumat dəyişdirilib")
    ct = unpack9(body[41:], nb * DIM)
    prev = [0] * DIM
    syms = []
    for i in range(nb):
        c = ct[i * DIM:(i + 1) * DIM]
        x = block_decrypt(c, [round_params(k_enc, nonce, i, r) for r in range(ROUNDS)])
        syms += [(a - b) % P for a, b in zip(x, prev)]
        prev = c
    end = len(syms) - 1 - syms[::-1].index(256)
    if any(syms[end + 1:]) or any(s > 255 for s in syms[:end]):
        raise ValueError("Padding xətası")
    return bytes(syms[:end])


# ---------------------------------------------------------------- testlər
def run_tests():
    import random
    ok = True
    def check(name, cond):
        nonlocal ok
        ok &= bool(cond)
        print(f"  [{'PASS' if cond else 'FAIL'}] {name}")

    pw = "test-parol-2026"
    print("Funksional testlər:")
    for size in (0, 1, 17, 18, 19, 35, 255, 1024):
        m = os.urandom(size)
        check(f"round-trip {size} bayt", decrypt(encrypt(m, pw), pw) == m)
    msg = "Salam dünya — VQF-256 v3 ilə qorunur. Şəki, Gəncə, Ağdam.".encode()
    c1, c2 = encrypt(msg, pw), encrypt(msg, pw)
    check("eyni mətn, fərqli çıxış (təsadüfi salt/nonce)", c1 != c2)
    try:
        decrypt(c1, "sehv-parol1"); check("səhv parol rədd edilir", False)
    except ValueError:
        check("səhv parol rədd edilir", True)
    bad = bytearray(c1); bad[50] ^= 1
    try:
        decrypt(bytes(bad), pw); check("1 bit dəyişiklik rədd edilir", False)
    except ValueError:
        check("1 bit dəyişiklik rədd edilir", True)

    rnd = random.Random(1)
    key, nonce = os.urandom(32), os.urandom(16)
    prm = [round_params(key, nonce, 0, r) for r in range(ROUNDS)]
    good = all(block_decrypt(block_encrypt(x, prm), prm) == x
               for x in ([rnd.randrange(P) for _ in range(DIM)] for _ in range(2000)))
    check("2000 təsadüfi blok: F^-1(F(x)) = x", good)
    n, nni, _, _ = prm[0]
    x = [rnd.randrange(P) for _ in range(DIM)]
    check("refleksiya involyutivdir: R(R(x)) = x", reflect(reflect(x, n, nni), n, nni) == x)
    q = lambda v: sum(t * t for t in v) % P
    check("refleksiya kvadratik formanı saxlayır", q(reflect(x, n, nni)) == q(x))
    try:
        encrypt(b"x", "qisa7ch"); check("7 simvollu parol rədd edilir", False)
    except ValueError:
        check("7 simvollu parol rədd edilir", True)
    try:
        encrypt(b"x", "a" * 21); check("21 simvollu parol rədd edilir", False)
    except ValueError:
        check("21 simvollu parol rədd edilir", True)
    g = generate_password()
    check("uzunluq gizlədilir: 1 və 60 bayt eyni ölçüdə", len(encrypt(b"a", pw)) == len(encrypt(b"b" * 60, pw)))
    check(f"generator: 20 simvol, ≈{password_bits(g):.0f} bit", len(g) == 20 and decrypt(encrypt(b"ok", g), g) == b"ok")
    print("Nəticə:", "HAMISI KEÇDİ" if ok else "XƏTA VAR")
    return ok


def analysis(samples=3000):
    """Diffuziya və paylanma statistikası (tək blok səviyyəsində, KDF-siz)."""
    import random
    rnd = random.Random(7)
    res = {}
    key, nonce = os.urandom(32), os.urandom(16)
    prm = [round_params(key, nonce, 0, r) for r in range(ROUNDS)]
    # 1) açıq mətndə 1 koordinat dəyişəndə neçə çıxış koordinatı dəyişir
    tot = 0
    for _ in range(samples):
        x = [rnd.randrange(P) for _ in range(DIM)]
        y = list(x); j = rnd.randrange(DIM); y[j] = (y[j] + rnd.randrange(1, P)) % P
        a, b = block_encrypt(x, prm), block_encrypt(y, prm)
        tot += sum(u != v for u, v in zip(a, b))
    res["pt_diffusion"] = tot / samples
    # 2) açarda 1 bit dəyişəndə
    tot = 0
    for _ in range(samples // 10):
        k2 = bytearray(key); bit = rnd.randrange(256); k2[bit // 8] ^= 1 << (bit % 8)
        p2 = [round_params(bytes(k2), nonce, 0, r) for r in range(ROUNDS)]
        x = [rnd.randrange(P) for _ in range(DIM)]
        tot += sum(u != v for u, v in zip(block_encrypt(x, prm), block_encrypt(x, p2)))
    res["key_diffusion"] = tot / (samples // 10)
    # 3) raund sayına görə diffuziya (1 koordinat dəyişikliyi)
    per_round = []
    for R in range(1, ROUNDS + 1):
        t = 0
        for _ in range(1000):
            x = [rnd.randrange(P) for _ in range(DIM)]
            y = list(x); y[0] = (y[0] + 1) % P
            a, b = block_encrypt(x, prm[:R]), block_encrypt(y, prm[:R])
            t += sum(u != v for u, v in zip(a, b))
        per_round.append(t / 1000)
    res["per_round"] = per_round
    # 4) sabit açıq mətnin (sıfırlar) şifrəli simvollarının paylanması — chi-kvadrat
    counts = [0] * P
    zero = [0] * DIM
    N = 0
    for i in range(1500):
        pr = [round_params(key, nonce, i, r) for r in range(ROUNDS)]
        for s in block_encrypt(zero, pr):
            counts[s] += 1; N += 1
    e = N / P
    res["chi2"] = sum((c - e) ** 2 / e for c in counts)
    res["chi2_n"] = N
    # 5) sürət
    m = os.urandom(4096)
    t0 = time.perf_counter(); c = encrypt(m, "xxxxxxxx"); t1 = time.perf_counter()
    decrypt(c, "xxxxxxxx"); t2 = time.perf_counter()
    res["enc_4k"] = t1 - t0; res["dec_4k"] = t2 - t1
    t0 = time.perf_counter(); derive_keys("x", b"0" * 16); res["kdf"] = time.perf_counter() - t0
    res["overhead"] = len(c) - len(m)
    return res


# ---------------------------------------------------------------- CLI
def main():
    ap = argparse.ArgumentParser(description="VQF-256 v3 tədqiqat prototipi")
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("test"); sp.add_parser("analyze")
    g = sp.add_parser("genpass"); g.add_argument("--length", type=int, default=PW_MAX)
    c = sp.add_parser("strength"); c.add_argument("password")
    for c in ("enc", "dec"):
        p = sp.add_parser(c)
        p.add_argument("--password", required=True)
        p.add_argument("--input"); p.add_argument("--output")
        p.add_argument("--text", help="enc: birbaşa mətn; dec: base64 mətn")
    a = ap.parse_args()
    if a.cmd == "test":
        sys.exit(0 if run_tests() else 1)
    if a.cmd == "genpass":
        pw = generate_password(a.length); check_password(pw)
        print(pw); print(f"≈ {len(pw) * 6.55:.0f} bit (təsadüfi, 94 simvol)", file=sys.stderr); return
    if a.cmd == "strength":
        b = check_password(a.password)
        print(f"Maksimum ≈ {b:.0f} bit (yalnız təsadüfi seçilibsə; söz/ad olarsa xeyli az)"); return
    if a.cmd == "analyze":
        for k, v in analysis().items():
            print(f"{k}: {v}")
        return
    if a.cmd == "enc":
        data = a.text.encode() if a.text is not None else open(a.input, "rb").read()
        out = encrypt(data, a.password)
        if a.output: open(a.output, "wb").write(out)
        else: print(base64.b64encode(out).decode())
    else:
        data = base64.b64decode(a.text) if a.text else open(a.input, "rb").read()
        out = decrypt(data, a.password)
        if a.output: open(a.output, "wb").write(out)
        else: sys.stdout.write(out.decode("utf-8", "replace") + "\n")


if __name__ == "__main__":
    main()

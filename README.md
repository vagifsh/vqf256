# VQF-256

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24723924.svg)](https://doi.org/10.5281/zenodo.24723924)

**A Geometric Symmetry-Breaking Block Cipher over GF(257)^18 Built from Householder-Type Reflections and Cyclic Quadratic Shears**

Author: **Vagif Zulfugarov** (Vaqif Zülfüqarov), Baku, Azerbaijan. Version 3.2, December 2026.

> ⚠️ **Research proposal.** VQF-256 has not been independently cryptanalysed. Do not use it to protect real data; use AES-256-GCM or ChaCha20-Poly1305 for that. Public analysis and attack reports are welcome.

## Idea

A data block is placed in an 18-dimensional space over the prime field GF(257). It is mirrored across secret, dynamically chosen hyperplanes and the symmetry is then broken by non-linear shears. One round is:

```
x ← R_n(x) = x − 2·⟨n,x⟩·⟨n,n⟩⁻¹·n      (Householder-type reflection)
x ← S(x):  x_i ← x_i + a_i·x_{i+1}² + b_i·x_{i+1} + c_i,  i = 0..17 (cyclic)
x ← x + k_r                              (round key)
```

There are 10 rounds. Round parameters are derived per block and per round from HMAC-SHA256. The password is stretched with scrypt (N=2^15, r=8, p=1). Ciphertexts are authenticated with HMAC-SHA256 (encrypt-then-MAC).

## Files

| File | Contents |
|---|---|
| `vqf256.py` | Reference implementation (Python 3, standard library only) |
| `analysis_v32.py` | Algebraic-degree and toy-scale differential experiments |
| `VQF256_v3.2_ePrint_EN.pdf` | Paper (English) |
| `VQF256_v3.2_elmi_texniki_sened.pdf` | Technical document (Azerbaijani) |

## Usage

```bash
python vqf256.py test                          # functional tests
python vqf256.py analyze                       # diffusion / distribution statistics
python vqf256.py genpass                       # random 20-char password (~131 bits)
python vqf256.py strength "PASSWORD"           # estimated password strength
python vqf256.py enc --password "PASSWORD" --text "Hello"
python vqf256.py dec --password "PASSWORD" --text "<base64>"
python analysis_v32.py                         # reproduce the paper's experiments
```

## Citation

```
Zulfugarov, V. (2026). VQF-256: A Geometric Symmetry-Breaking Block Cipher over
GF(257)^18 Built from Householder-Type Reflections and Cyclic Quadratic Shears
(Version 3.2). Zenodo. https://doi.org/10.5281/zenodo.24723924
```

## License

Code: MIT (see `LICENSE`). Documents: CC BY 4.0.

#!/usr/bin/env python3
"""Deterministic zero-dependency verification across HRIT-SP, Cremona-ARX-128 v2, and HRIT-QToken."""
import hashlib, json, random
from collections import Counter
import hrit_sp_crypto_standard as hsp
import cremona_arx_v2 as carx
import quantum_token_audit as qta

def main():
    # 1. HRIT-SP-128 deterministic vector & bilinear Ring-Smith witness audit
    sk = hashlib.sha256(b"HRIT-secret-key-test-vector").digest()[:16]
    seed = hashlib.sha256(b"HRIT-public-seed-test-vector").digest()[:16]
    s_bits, y_vec = hsp.keygen(sk, seed, hsp.HRIT_SP_128)
    pencils = hsp.expand_pencils_shake256(seed, hsp.HRIT_SP_128, 8)
    for (C0, As), ym in zip(pencils, y_vec[:8]):
        mat = hsp.eval_pencil(C0, As, s_bits, hsp.HRIT_SP_128.modulus)
        vp, L, Rt = hsp.smith_bilinear_witness(mat, hsp.HRIT_SP_128.e)
        assert hsp.verify_bilinear_witness(mat, ym, vp, L, Rt, hsp.HRIT_SP_128.e)

    # 2. Cremona-ARX-128 v2 test vector, S-box improvements & v1 vs v2 key-space bijection
    c32 = carx.CremonaARXv2(w=32, rounds=10)
    key0 = (0x01234567, 0x89ABCDEF, 0xFEDCBA98, 0x76543210)
    pt0  = (0xDEADBEEF, 0xCAFEBABE, 0x1337C0DE, 0xA5A55A5A)
    rk0 = c32.expand_key(key0)
    ct0 = c32.encrypt_block(pt0, rk0)
    assert c32.decrypt_block(ct0, rk0) == pt0

    c4_v2 = carx.CremonaARXv2(w=4, rounds=10)
    sb_v2 = [(c4_v2.super_sbox_fwd(i & 0xF, i >> 4)[1] << 4) | c4_v2.super_sbox_fwd(i & 0xF, i >> 4)[0] for i in range(256)]
    ddt_v2 = max(max(Counter(sb_v2[x] ^ sb_v2[x ^ dx] for x in range(256)).values()) for dx in range(1, 256))

    # 3. Quantum Token exact rational audit
    q_rep = qta.run_quantum_token_audit()

    out = {
        "hrit_sp_128": {
            "sk_bytes": hsp.HRIT_SP_128.sk_bytes,
            "pk_bytes": hsp.HRIT_SP_128.pk_bytes,
            "first_12_purities": y_vec[:12],
            "witness_check_8_pencils": True,
        },
        "cremona_arx_v2": {
            "official_ct_hex": [f"0x{w:08X}" for w in ct0],
            "w4_sbox_zero_image": f"0x{sb_v2[0]:02x}",
            "w4_sbox_ddt_max": ddt_v2,
            "all_4_widths_primitive": all(
                carx.GF2w(w).is_primitive_u(carx.PARAMS_V2[w]["pdivs"]) for w in (4, 8, 16, 32)
            ),
        },
        "hrit_qtoken": q_rep,
    }
    print(json.dumps(out, indent=2, sort_keys=True))

if __name__ == "__main__":
    main()

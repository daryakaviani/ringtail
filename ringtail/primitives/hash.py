import hashlib
import hmac
from typing import List, Tuple
from ..core.polynomial import Polynomial, PolynomialVector, PolynomialMatrix
from ..core.config import KAPPA, N

def hash_to_challenge(vk: PolynomialVector, message: bytes, h: PolynomialVector) -> Polynomial:

    hasher = hashlib.shake_256()
    
    # add public key
    for poly in vk.polys:
        hasher.update(poly.to_bytes())
    
    
    hasher.update(message)
    
    # add commitment
    for poly in h.polys:
        hasher.update(poly.to_bytes())
    
    digest = hasher.digest(N // 2)  # enough bytes for sparse ternary
    
    coeffs = [0] * N
    hamming_weight = 60 
    
    # use digest to select positions and signs
    positions = set()
    idx = 0
    for byte in digest:
        if len(positions) >= hamming_weight:
            break
        pos = int.from_bytes(bytes([byte, digest[(idx + 1) % len(digest)]]), 'big') % N
        positions.add(pos)
        idx += 2
    
    positions = sorted(list(positions))[:hamming_weight]
    
    for i, pos in enumerate(positions):
        sign = 1 if digest[i % len(digest)] & 1 else -1
        coeffs[pos] = sign
    
    return Polynomial(coeffs, vk.modulus)


def prf(key: bytes, sid: int, party_id: int, modulus: int) -> Polynomial:

    input_data = key + sid.to_bytes(4, 'big') + party_id.to_bytes(4, 'big')
    
    hasher = hashlib.shake_256(input_data)
    random_bytes = hasher.digest(N * 8)  # enough for n coefficients
    
    coeffs = []
    for i in range(N):
        val = int.from_bytes(random_bytes[i*8:(i+1)*8], 'big') % modulus
        coeffs.append(val)
    
    return Polynomial(coeffs, modulus)


def compute_mac(key: bytes, data: bytes) -> bytes:
    """compute hmac-sha256 mac"""
    return hmac.new(key, data, hashlib.sha256).digest()


def verify_mac(key: bytes, data: bytes, mac: bytes) -> bool:
    """verify hmac-sha256 mac"""
    expected = compute_mac(key, data)
    return hmac.compare_digest(expected, mac)


def hash_transcript(sid: int, party_ids: List[int], commitments: List[PolynomialMatrix]) -> bytes:
    """hash the protocol transcript for mac generation"""
    hasher = hashlib.sha256()
    
    hasher.update(sid.to_bytes(4, 'big'))
    
    for pid in sorted(party_ids):
        hasher.update(pid.to_bytes(4, 'big'))
    
    for mat in commitments:
        for row in mat.rows:
            for poly in row:
                hasher.update(poly.to_bytes())
    
    return hasher.digest()
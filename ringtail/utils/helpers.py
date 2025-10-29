import numpy as np
from typing import List
from ..core.polynomial import Polynomial, PolynomialVector, PolynomialMatrix

def aggregate_signature_shares(shares: List[Polynomial]) -> Polynomial:
    result = shares[0]
    for i in range(1, len(shares)):
        result = result.add(shares[i])
    return result


def serialize_matrix(matrix: PolynomialMatrix) -> bytes:
    """serialize polynomial matrix to bytes"""
    data = b''
    data += len(matrix.rows).to_bytes(4, 'big')
    data += len(matrix.rows[0]).to_bytes(4, 'big')
    
    for row in matrix.rows:
        for poly in row:
            poly_bytes = poly.to_bytes()
            data += len(poly_bytes).to_bytes(4, 'big')
            data += poly_bytes
    
    return data


def deserialize_matrix(data: bytes, modulus: int) -> PolynomialMatrix:
    """deserialize polynomial matrix from bytes"""
    offset = 0
    n_rows = int.from_bytes(data[offset:offset+4], 'big')
    offset += 4
    n_cols = int.from_bytes(data[offset:offset+4], 'big')
    offset += 4
    
    rows = []
    for i in range(n_rows):
        row = []
        for j in range(n_cols):
            length = int.from_bytes(data[offset:offset+4], 'big')
            offset += 4
            poly_bytes = data[offset:offset+length]
            offset += length
            row.append(Polynomial.from_bytes(poly_bytes, modulus))
        rows.append(row)
    
    return PolynomialMatrix(rows)


def print_signature_info(signature: tuple, verbose: bool = False):
    """print information about a signature"""
    c, z = signature
    print(f"challenge norm: {c.norm():.2f}")
    print(f"response norm: {z.norm():.2f}")
    
    if verbose:
        print(f"challenge hamming weight: {np.count_nonzero(c.coeffs)}")
        print(f"response coefficients range: [{z.coeffs.min()}, {z.coeffs.max()}]")
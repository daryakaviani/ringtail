import numpy as np
from typing import List, Tuple
from ..core.polynomial import Polynomial, PolynomialVector
from ..core.config import Q, N

class ShamirSecretSharing:
    """shamir secret sharing over polynomial rings"""
    
    def __init__(self, threshold: int, num_parties: int, modulus: int = Q):
        self.threshold = threshold
        self.num_parties = num_parties
        self.modulus = modulus
    
    def share_vector(self, secret: PolynomialVector) -> List[PolynomialVector]:
        dim = secret.dim
        shares = [PolynomialVector.zero(dim, self.modulus) for _ in range(self.num_parties)]
        
        # share each polynomial in the vector independently
        for i in range(dim):
            poly_shares = self._share_polynomial(secret.polys[i])
            for j in range(self.num_parties):
                shares[j].polys[i] = poly_shares[j]
        
        return shares
    
    def _share_polynomial(self, secret: Polynomial) -> List[Polynomial]:
        
        coeffs = [secret]
        for _ in range(self.threshold - 1):
            coeffs.append(Polynomial.random(self.modulus))
        
        # evaluate polynomial at points 1, 2, ..., num_parties
        shares = []
        for party_id in range(1, self.num_parties + 1):
            share = self._evaluate_sharing_poly(coeffs, party_id)
            shares.append(share)
        
        return shares
    
    def _evaluate_sharing_poly(self, coeffs: List[Polynomial], x: int) -> Polynomial:
        """evaluate polynomial at point x using horner's method"""
        result = coeffs[-1]
        for i in range(len(coeffs) - 2, -1, -1):
            result = result.scalar_mul(x).add(coeffs[i])
        return result
    
    def reconstruct_vector(self, shares: List[Tuple[int, PolynomialVector]]) -> PolynomialVector:

        if len(shares) < self.threshold:
            raise ValueError(f"need at least {self.threshold} shares")
        
        shares = shares[:self.threshold]  # use only threshold shares
        dim = shares[0][1].dim
        
        result = PolynomialVector.zero(dim, self.modulus)
        
        # reconstruct each polynomial independently
        for i in range(dim):
            poly_shares = [(pid, share.polys[i]) for pid, share in shares]
            result.polys[i] = self._reconstruct_polynomial(poly_shares)
        
        return result
    
    def _reconstruct_polynomial(self, shares: List[Tuple[int, Polynomial]]) -> Polynomial:
        """reconstruct polynomial using lagrange interpolation"""
        party_ids = [pid for pid, _ in shares]
        
        result = Polynomial.zero(self.modulus)
        
        for i, (pid_i, share_i) in enumerate(shares):
            # compute lagrange coefficient
            lagrange = self._lagrange_coefficient(pid_i, party_ids)
            
            result = result.add(share_i.scalar_mul(lagrange))
        
        return result
    
    def _lagrange_coefficient(self, party_id: int, party_ids: List[int]) -> int:
        """compute lagrange coefficient for party_id at x=0"""
        numerator = 1
        denominator = 1
        
        for pid in party_ids:
            if pid != party_id:
                numerator = (numerator * (-pid)) % self.modulus
                denominator = (denominator * (party_id - pid)) % self.modulus
        
        # compute modular inverse
        denom_inv = pow(denominator, -1, self.modulus)
        return (numerator * denom_inv) % self.modulus
    
    def get_lagrange_coefficient(self, party_id: int, subset: List[int]) -> int:
        return self._lagrange_coefficient(party_id, subset)
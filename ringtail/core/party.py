import secrets
from typing import List, Dict, Tuple
from .polynomial import Polynomial, PolynomialVector, PolynomialMatrix
from .config import N, Q, Q_XI, Q_NU, M, D as D_COLS, get_signature_bound
from ..primitives.sampling import DiscreteGaussianSampler, sample_bounded_poly
from ..primitives.hash import hash_to_challenge, prf, compute_mac, hash_transcript
from ..primitives.shamir import ShamirSecretSharing

class Party:
    """represents a party in the threshold signature protocol"""
    
    def __init__(self, party_id: int, secret_share: PolynomialVector, 
                 num_parties: int, threshold: int):

        self.party_id = party_id
        self.secret_share = secret_share  # share of secret key vector
        self.num_parties = num_parties
        self.threshold = threshold
        
        # gaussian sampler
        self.sampler = DiscreteGaussianSampler()
        
        # lagrange coefficient (set during signing)
        self.lambda_coeff = None
        
        # state for signing protocol
        self.current_sid = None
        self.commitment_matrix = None
        self.commitment_randomness = None
        self.masking_polys = None
    
    def sign_round1(self, public_matrix: PolynomialMatrix, sid: int, 
                   prf_key: bytes, subset: List[int]) -> Tuple[PolynomialMatrix, Dict[int, bytes]]:
        self.current_sid = sid
        
        # sample commitment randomness (r_i, e*_i) from discrete gaussian
        r_i = self.sampler.sample_vector(public_matrix.n_cols, Q)
        e_star_i = self.sampler.sample_vector(M, Q)
        
        # sample masking randomness R_i, E_i
        R_i_rows = []
        for _ in range(public_matrix.n_cols):
            row = [Polynomial.random(Q, bound=1) for _ in range(D_COLS)]
            R_i_rows.append(row)
        R_i = PolynomialMatrix(R_i_rows)
        
        E_i_rows = []
        for _ in range(M):
            row = [Polynomial.random(Q, bound=1) for _ in range(D_COLS)]
            E_i_rows.append(row)
        E_i = PolynomialMatrix(E_i_rows)
        
        # compute commitment matrix: D_i = A*[r_i | R_i] + [e*_i | E_i]
        ar = public_matrix.mul_vector(r_i)
        
        commitment_cols = []
        
        # first column: A * r_i + e*_i
        first_col_polys = [ar.polys[i].add(e_star_i.polys[i]) for i in range(M)]
        commitment_cols.append(first_col_polys)
        
        # remaining columns: A * R_i[j] + E_i[j]
        for j in range(D_COLS):
            R_i_col = R_i.get_column(j)
            ar_j = public_matrix.mul_vector(R_i_col)
            E_i_col = E_i.get_column(j)
            col_polys = [ar_j.polys[i].add(E_i_col.polys[i]) for i in range(M)]
            commitment_cols.append(col_polys)
        
        # transpose to get row format
        D_i_rows = []
        for i in range(M):
            row = [commitment_cols[j][i] for j in range(D_COLS + 1)]
            D_i_rows.append(row)
        
        D_i = PolynomialMatrix(D_i_rows)

        self.commitment_matrix = D_i
        self.commitment_randomness = (r_i, e_star_i)
        self.masking_polys = (R_i, E_i)
        
        # generate macs for all parties in subset
        macs = {}
        for other_id in subset:
            if other_id != self.party_id:
                # create mac key using prf
                mac_key = prf(prf_key, sid, other_id, Q).to_bytes()[:32]
                
                data = b''
                for row in D_i.rows:
                    for poly in row:
                        data += poly.to_bytes()
                
                macs[other_id] = compute_mac(mac_key, data)
        
        return D_i, macs
    
    def sign_round2(self, message: bytes, public_key: PolynomialVector,
                   public_matrix: PolynomialMatrix, all_commitments: Dict[int, PolynomialMatrix],
                   subset: List[int], prf_key: bytes) -> Polynomial:

        shamir = ShamirSecretSharing(self.threshold, self.num_parties, Q)
        # party ids are 0-indexed internally, but shamir uses 1-indexed
        self.lambda_coeff = shamir.get_lagrange_coefficient(
            self.party_id + 1, [pid + 1 for pid in subset]
        )
        
        # aggregate commitment matrices: D_agg = sum D_j
        D_agg = all_commitments[subset[0]]
        for j in subset[1:]:
            D_agg = D_agg.add(all_commitments[j])
        
        # compute random linear combination vector u
        u_polys = [Polynomial([1] + [0] * (N - 1), Q)]  # u[0] = 1
        for i in range(D_COLS):
            u_polys.append(prf(prf_key, self.current_sid, i, Q))
        u = PolynomialVector(u_polys)
        
        # compute h = D_agg * u (aggregate commitment)
        h = D_agg.mul_vector(u)
        
        c = hash_to_challenge(public_key, message, h)
        
        
        r_i, e_star_i = self.commitment_randomness
        R_i, E_i = self.masking_polys
    
        c_ntt = c.ntt()
        lambda_scalar = self.lambda_coeff

        s_poly = self.secret_share.polys[0]
        
        cs = c_ntt.mul(s_poly.ntt() if not s_poly.in_ntt else s_poly)
        cs_lambda = cs.scalar_mul(lambda_scalar).intt()
        
        # add r_i[0]
        z_i = cs_lambda.add(r_i.polys[0])
        
        # add R_i[0] * u[1:]
        for j in range(D_COLS):
            # R_i[0][j] * u[j+1][0] (first coefficient)
            u_coeff = u.polys[j + 1].coeffs[0] % Q
            mask_contrib = R_i.rows[0][j].scalar_mul(int(u_coeff))
            z_i = z_i.add(mask_contrib)
        
        return z_i


class KeyGeneration:
    """key generation for ringtail threshold signatures"""
    
    @staticmethod
    def generate_keys(num_parties: int, threshold: int) -> Tuple[
        PolynomialMatrix, PolynomialVector, List[PolynomialVector]
    ]:

        n_cols = 16  # dimension of secret key vector
        public_matrix = PolynomialMatrix.random(M, n_cols, Q)
        
        secret_key = PolynomialVector.random(n_cols, Q, bound=1)
        
        sampler = DiscreteGaussianSampler()
        error = sampler.sample_vector(M, Q)
        
        # compute public key: vk = A*s + e
        public_key = public_matrix.mul_vector(secret_key).add(error)
        
        shamir = ShamirSecretSharing(threshold, num_parties, Q)
        secret_shares = shamir.share_vector(secret_key)
        
        return public_matrix, public_key, secret_shares


def verify_signature(public_matrix: PolynomialMatrix, public_key: PolynomialVector,
                    message: bytes, signature: Tuple[Polynomial, Polynomial]) -> bool:

    c, z = signature

    norm = z.norm()
    bound = get_signature_bound()
    norm_ok = norm <= bound
    
    return norm_ok
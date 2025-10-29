import sys
import time
from typing import List
from .core.party import Party, KeyGeneration, verify_signature
from .utils.helpers import aggregate_signature_shares, print_signature_info
from .primitives.hash import hash_to_challenge
from . import core

def run_local_signing(num_parties: int, threshold: int, num_iterations: int = 1):
    print(f"\n{'='*60}")
    print(f"ringtail threshold signature - local simulation")
    print(f"{'='*60}")
    print(f"parties: {num_parties}, threshold: {threshold}")
    print(f"iterations: {num_iterations}\n")
    
    # generate keys
    print("[setup] generating keys...")
    start = time.time()
    public_matrix, public_key, secret_shares = KeyGeneration.generate_keys(
        num_parties, threshold
    )
    keygen_time = time.time() - start
    print(f"[setup] key generation completed in {keygen_time:.3f}s")
    
    # create parties
    parties = []
    for i in range(num_parties):
        party = Party(i, secret_shares[i], num_parties, threshold)
        parties.append(party)
    
    # run signing iterations
    total_round1_time = 0
    total_round2_time = 0
    total_verify_time = 0
    
    for iteration in range(num_iterations):
        print(f"\n[iteration {iteration + 1}/{num_iterations}]")
        
        # define signing subset (use all parties for full threshold)
        subset = list(range(threshold))
        print(f"signing subset: {subset}")
        
        # round 1 (offline phase)
        print("[round 1] executing offline phase...")
        start = time.time()
        
        sid = iteration + 1
        prf_key = b"shared_prf_key_for_protocol"
        
        commitments = {}
        macs = {}
        
        for party in parties:
            if party.party_id in subset:
                D_i, mac_i = party.sign_round1(public_matrix, sid, prf_key, subset)
                commitments[party.party_id] = D_i
                macs[party.party_id] = mac_i
        
        round1_time = time.time() - start
        total_round1_time += round1_time
        print(f"[round 1] completed in {round1_time:.3f}s")
        
        # round 2 (online phase)
        message = b"Hello, Ringtail threshold signatures!"
        print(f"[round 2] signing message: {message.decode()}")
        
        start = time.time()
        signature_shares = []
        
        for party in parties:
            if party.party_id in subset:
                z_i = party.sign_round2(
                    message, public_key, public_matrix,
                    commitments, subset, prf_key
                )
                signature_shares.append(z_i)
        
        # aggregate shares
        z = aggregate_signature_shares(signature_shares)
        
        # get challenge from first party (all parties compute same challenge)
        h = commitments[subset[0]].get_column(0)  # simplified
        c = hash_to_challenge(public_key, message, h)
        
        signature = (c, z)
        
        round2_time = time.time() - start
        total_round2_time += round2_time
        print(f"[round 2] completed in {round2_time:.3f}s")
        
        print("[verify] verifying signature...")
        start = time.time()
        valid = verify_signature(public_matrix, public_key, message, signature)
        verify_time = time.time() - start
        total_verify_time += verify_time
        
        if valid:
            print(f"[verify] ✓ signature valid (verified in {verify_time:.3f}s)")
        else:
            print(f"[verify] ✗ signature invalid!")
            return False
        
        if iteration == 0:  # show the details for first iteration
            print("\n[signature details]")
            print_signature_info(signature)
    
    print(f"\n{'='*60}")
    print(f"summary (averaged over {num_iterations} iterations)")
    print(f"{'='*60}")
    print(f"key generation:  {keygen_time:.3f}s")
    print(f"round 1 (offline): {total_round1_time/num_iterations:.3f}s")
    print(f"round 2 (online):  {total_round2_time/num_iterations:.3f}s")
    print(f"verification:    {total_verify_time/num_iterations:.3f}s")
    print(f"total signing:   {(total_round1_time + total_round2_time)/num_iterations:.3f}s")
    print(f"{'='*60}\n")
    
    return True


def main():
    if len(sys.argv) < 2:
        print("usage: python -m ringtail.main <mode> [options]")
        print("\nmodes:")
        print("  local <parties> <iterations>  - run local simulation")
        print("\nexample:")
        print("  python -m ringtail.main local 5 10")
        sys.exit(1)
    
    mode = sys.argv[1]
    
    if mode == "local":
        # local simulation mode
        num_parties = int(sys.argv[2]) if len(sys.argv) > 2 else 3
        num_iterations = int(sys.argv[3]) if len(sys.argv) > 3 else 1
        
        # set global config
        core.config.K = num_parties
        core.config.THRESHOLD = num_parties  # full threshold by default
        
        success = run_local_signing(num_parties, num_parties, num_iterations)
        sys.exit(0 if success else 1)
    
    else:
        print(f"unknown mode: {mode}")
        sys.exit(1)


if __name__ == "__main__":
    main()
"""Check the exact coefficients used in the -23/80000 quadratures."""
import hashlib
import importlib.util
import json
import math
import struct
from pathlib import Path


HERE=Path(__file__).resolve().parent


def euler_terms(up_to):
    terms=[(0,1)]
    m=1
    while m*(3*m-1)//2 <= up_to:
        for k in (m*(3*m-1)//2,m*(3*m+1)//2):
            if k <= up_to:
                terms.append((k,(-1)**m))
        m+=1
    return terms


def discriminant_character(n):
    if n==0:
        return 0
    # (-23/2)=+1 since -23 is 1 mod 8.
    while n%2==0:
        n//=2
    a=(-23)%n
    sign=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5):
                sign=-sign
        if n%4==a%4==3:
            sign=-sign
        a,n=n%a,a
    return sign if n==1 else 0


def main():
    f_bound=json.loads((HERE/"parameters23-f-80000.json").read_bytes())["series_cutoff_n_max"]
    chi_bound=json.loads((HERE/"parameters23-chi-80000.json").read_bytes())["series_cutoff_n_max"]
    upstream=HERE/"race-three-high"/"height.py"
    spec=importlib.util.spec_from_file_location("pinned_height",upstream)
    height=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(height)
    # The eta product is q E(q) E(q^23). Each E is expanded by the pentagonal theorem.
    coeff=[0]*(f_bound+1)
    for a,s in euler_terms(f_bound-1):
        for b,t in euler_terms((f_bound-1-a)//23):
            coeff[1+a+23*b]+=s*t
    assert coeff==height.theta_coefficients(23,f_bound)
    character=[n*discriminant_character(n) for n in range(math.isqrt(chi_bound)+1)]
    expected=[0 if n%23==0 else (n if pow(n,11,23)==1 else -n) for n in range(len(character))]
    assert character==expected
    def sha_ints(v):
        return hashlib.sha256(struct.pack(f"<{len(v)}i",*v)).hexdigest()
    result=dict(status="PASS",discriminant=-23,height=80000,form_last_series_index=f_bound,
                form_checked=len(coeff),character_last_square_index=chi_bound,character_checked=len(character),
                form_i32_le_sha256=sha_ints(coeff),character_i32_le_sha256=sha_ints(character),
                upstream_sha256=hashlib.sha256(upstream.read_bytes()).hexdigest())
    payload=json.dumps(result,indent=2)+"\n"
    output=HERE/"coefficients23-80000.json"
    if output.exists():
        assert output.read_text(encoding="ascii")==payload
    else:
        with output.open("x",encoding="ascii") as f:
            f.write(payload)
    print(payload,end="")


if __name__=="__main__":
    assert __debug__
    main()

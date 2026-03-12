import os
os.environ['PATH'] = '/home/nflight11/miniforge3/envs/sage/bin:' + os.environ['PATH']
from sage.all import *
from sage.all import pretty_print_default
pretty_print_default(True)

def anticyclotomic_generator(p):
    K = CyclotomicField(p, names='ζ'); z = K.gen()
    S_ideal = K.ideal(1-z); SU = K.S_unit_group(S=K.primes_above(p))
    inf_gens = [K(u.value()) for u in SU.gens() if u.value().multiplicative_order() == Infinity]
    print(f"--- Testing p = {p} ---")
    print(f"Number of infinite order generators: {len(inf_gens)}")
    print(f"List of infinite order generators: {inf_gens}")
    # for gen in inf_gens:
    #     print(f'{gen}: Minpoly as {gen.minpoly()}')
    #     print(f'Norm: {gen.norm()}')

    sigma = K.hom([z**-1], K); valid_alphas = []
    num_gens = len(inf_gens)
    if num_gens >= 2:
        for a in range(p):
            for b in range(p):
                if a == 0 and b == 0: continue
                alpha = (inf_gens[0]**a) * (inf_gens[1]**b)
                test_val = sigma(alpha) / alpha
                if test_val.is_nth_power(p): valid_alphas.append((alpha,(a,b)))
    return valid_alphas,inf_gens

results,gens = anticyclotomic_generator(5)
for alpha,exponents in results:
    str = f'Valid value: {alpha} = '
    for i in range(len(gens)): str += f'({gens[i]})^{exponents[i]} {"*" if i != len(gens)-1 else ""} '
    print(str)
  
seen_fields = []
unique_results = []

for res in results:
    alpha = res['val']
    is_duplicate = False
    for seen_alpha in seen_fields:
        for i in range(1, p):
            if (alpha / (seen_alpha**i)).is_nth_power(p):
                is_duplicate = True
                break
        if is_duplicate: break

    if not is_duplicate:
        seen_fields.append(alpha)
        unique_results.append(res)

# --- 최종 출력 부분 ---
print(f"\n{'Exponents':<10} | {'Canonical Form':<20} | {'Algebraic Identity'}")
print("-" * 75)

for res in unique_results:
    a, b = res['exp']
    expr = f"e0^{a} * e1^{b}" if a != 0 and b != 0 else (f"e0^{a}" if a != 0 else f"e1^{b}")
    identity = res['id']
    norm_val = res['val'].norm()
    print(f"{expr:<10} | {identity:<20} | Norm: {norm_val}")
print("\n* Note: e0, e1 are the infinite order generators found by SU.gens()")

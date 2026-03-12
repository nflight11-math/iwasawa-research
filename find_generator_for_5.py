import os
os.environ['PATH'] = '/home/nflight11/miniforge3/envs/sage/bin:' + os.environ['PATH']
from sage.all import *
from sage.all import pretty_print_default
pretty_print_default(True)

def analyze_anticyclotomic_structure_final(p):
    # 1. 기초 체 설정 및 변수 선언
    K_base = CyclotomicField(p, names='ζ')
    z_gen = K_base.gen()
    x = polygen(QQ) # NameError 방지: 다항식 변수 x 정의

    # 2. S-unit group 계산
    S_primes = K_base.primes_above(p)
    SU = K_base.S_unit_group(S=S_primes)
    inf_gens = [K_base(u.value()) for u in SU.gens() if u.value().multiplicative_order() == Infinity]

    for gen in inf_gens: print(f'Norm of {gen} : {gen.norm()}')

    sigma = K_base.hom([z_gen**-1], K_base)
    candidates = []

    # p=5일 때 랭크 2이므로 3중 루프
    for a in range(p):
        for b in range(p):
            for c in range(p):
                if a == 0 and b == 0 and c == 0: continue
                alpha = (inf_gens[0]**a) * (inf_gens[1]**b) * (z_gen**c)

                # Anticyclotomic 조건: σ(α)/α ∈ (K_base^p)
                ratio = sigma(alpha) / alpha
                if ratio.is_nth_power(p):
                    candidates.append({'alpha': alpha, 'exps': (a, b, c)})

    # 4. 중복 제거 (Kummer Theory)
    unique_exts = []
    for cand in candidates:
        a_curr = cand['alpha']
        is_dup = False
        for seen in unique_exts:
            for i in range(1, p):
                if (a_curr / (seen['alpha']**i)).is_nth_power(p):
                    is_dup = True
                    break
            if is_dup: break
        if not is_dup:
            unique_exts.append(cand)

    print(f"--- 분석 결과: p = {p} ---")
    print(f"독립적인 Anticyclotomic 층 {len(unique_exts)}개를 발견했습니다.\n")
    print(f"{'No':<4} | {'Exponents':<12} | {'Norm':<12} | {'Beta in k0+'}")
    print("-" * 80)

    # 5. Descent 및 Beta 출력
    for idx, item in enumerate(unique_exts):
        alpha = item['alpha']
        ratio = sigma(alpha) / alpha
        delta = ratio.nth_root(p)

        # Hilbert 90을 이용한 실부분체 원소 beta 도출
        beta_real = None
        for i in range(p):
            u = z_gen**i + delta * sigma(z_gen**i)
            if u != 0:
                # beta = alpha / (u^p)는 sigma에 의해 고정됨 (beta in k0+)
                temp_beta = alpha / (u**p)
                if sigma(temp_beta) == temp_beta:
                    beta_real = temp_beta
                    break

        norm_str = str(alpha.norm())
        # Beta를 보기 좋게 출력 (ζ의 다항식 형태)
        print(f"{idx+1:<4} | {str(item['exps']):<12} | {norm_str:<12} | {beta_real}")

    return unique_exts

# 실행
if 'str' in globals(): del str
results = analyze_anticyclotomic_structure_final(5)

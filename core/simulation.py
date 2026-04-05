import numpy as np
from utils.distributions import calculate_lognormal_params


def monte_carlo_simulation(
    regimens,
    fu_mean, fu_std,
    vd_mean, vd_std,
    clt_mean, clt_std,
    mics,
    num_patients,
    target,
    ft_mic_function,
):
    fu_mu, fu_sigma = calculate_lognormal_params(fu_mean, fu_std)
    vd_mu, vd_sigma = calculate_lognormal_params(vd_mean, vd_std)
    clt_mu, clt_sigma = calculate_lognormal_params(clt_mean, clt_std)

    results = {}

    for mic in mics:
        results[mic] = []

        for regimen in regimens:
            success_count = 0

            for _ in range(num_patients):
                fu = max(np.random.lognormal(mean=fu_mu, sigma=fu_sigma), 0)
                vd = max(np.random.lognormal(mean=vd_mu, sigma=vd_sigma), 0)
                clt = max(np.random.lognormal(mean=clt_mu, sigma=clt_sigma), 0)

                ft_mic = ft_mic_function(
                    regimen=regimen,
                    fu=fu,
                    vd=vd,
                    mic=mic,
                    clt=clt,
                )

                if ft_mic is not None and ft_mic >= target:
                    success_count += 1

            pta = (success_count / num_patients) * 100
            results[mic].append((regimen, pta))

    return results
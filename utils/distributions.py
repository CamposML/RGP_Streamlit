import math


def calculate_lognormal_params(mean, std):
    variance = std ** 2
    mu = math.log(mean ** 2 / math.sqrt(variance + mean ** 2))
    sigma = math.sqrt(math.log(1 + variance / (mean ** 2)))
    return mu, sigma
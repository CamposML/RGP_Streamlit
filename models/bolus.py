import math


def calculate_ft_mic_bolus(regimen, fu, vd, mic, clt):
    """
    Calculates %fT > MIC for IV bolus administration
    using a one-compartment model with first-order elimination.
    """
    try:
        dose = regimen["dose"]
        interval_h = regimen["interval_h"]

        term1 = math.log((dose * fu) / (vd * mic))
        term2 = vd / clt
        term3 = 100 / interval_h
        ft_mic = term1 * term2 * term3
        return max(ft_mic, 0.0)
    except (ValueError, ZeroDivisionError, KeyError, TypeError):
        return None


def required_parameters():
    return ["dose", "interval_h"]
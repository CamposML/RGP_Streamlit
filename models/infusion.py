import math


def calculate_ft_mic_infusion(regimen, fu, vd, mic, clt):
    """
    Calculates %fT > MIC for IV infusion administration using a one-compartment
    model with first-order elimination.
    """
    try:
        dose = regimen["dose"]
        interval_h = regimen["interval_h"]
        infusion_time_h = regimen["infusion_time_h"]

        if infusion_time_h is None or infusion_time_h <= 0:
            return None

        if interval_h <= 0 or vd <= 0 or clt <= 0 or mic <= 0:
            return None

        r0 = dose * fu / infusion_time_h
        ke = clt / vd

        if (r0 / clt) <= mic:
            return 0.0

        term1 = infusion_time_h - (
            math.log((r0 / clt) / ((r0 / clt) - mic)) * (vd / clt)
        )

        numerator = (r0 / clt) * (1 - math.exp(-ke * infusion_time_h))
        if numerator <= 0 or numerator <= mic:
            term2 = 0.0
        else:
            term2 = math.log(numerator / mic) * (vd / clt)

        ft_mic = (term1 + term2) * (100.0 / interval_h)
        return max(ft_mic, 0.0)

    except (ValueError, ZeroDivisionError, KeyError, TypeError):
        return None


def required_parameters():
    return ["dose", "interval_h", "infusion_time_h"]
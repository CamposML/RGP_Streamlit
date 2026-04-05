def calculate_cfr(results, mic_distribution):
    """
    results format:
    {
        mic: [(regimen, pta), ...],
        ...
    }

    returns:
        [(regimen, cfr), ...]
    """
    cfr_map = []

    for mic, combinations in results.items():
        weight = mic_distribution.get(mic, 0.0)

        for regimen, pta in combinations:
            found = False
            for item in cfr_map:
                if item["regimen"] == regimen:
                    item["cfr"] += pta * weight
                    found = True
                    break

            if not found:
                cfr_map.append({
                    "regimen": regimen,
                    "cfr": pta * weight,
                })

    return cfr_map
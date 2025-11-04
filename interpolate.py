import numpy as np
from scipy.interpolate import interp1d

def interpolateAscan():
    list2 = []
    with open("waveconfig1/ins3000-000.dat", "r") as file:
        for i in file:
            list2.append(i)
    y = np.array(list2)
    y = y[2:].astype(float).reshape(246, 148, 398)
    ascan = y[:,147,299]
    ascan = ascan / np.max(np.abs(ascan))

    time = np.linspace(0, len(ascan)-1, len(ascan))
    interp = interp1d(time, ascan)
    time2 = np.linspace(0, len(ascan)-1, len(ascan)*1000)
    ascanInterp = interp(time2)
    return ascanInterp

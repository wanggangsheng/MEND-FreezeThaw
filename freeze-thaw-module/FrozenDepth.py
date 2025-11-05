import numpy as np
import pandas as pd

def tcum_f(temperatures):
    temperatures = np.array(temperatures)
    temperatures = -temperatures
    sum = 0
    for i, t in enumerate(temperatures):
        if t == 0:
            sum = 0
        else:
            sum += t
        temperatures[i] = sum
    return temperatures


def fDDF(date, Ts):
    df = pd.DataFrame({'Date': date, 'Ts': Ts})
    df['Date'] = pd.to_datetime(df['Date'], format='%Y%m%d')
    df['Year'] = df['Date'].dt.year

    df['Ts'] = df['Ts'].rolling(window=10, min_periods=1, center=True).mean()

    TsFrozen_list = []

    for year in df['Year'].unique():

        year_data = df[df['Year'] == year]
        Ts = year_data['Ts'].values
        count = 0
        thawing_start = None
        thawing_end = None

        for i, t in enumerate(Ts):
            if t >= 0:
                count += 1
            if count == 7:
                thawing_start = i - 6
                break

        if thawing_start is None:  ##when no thawing period is found
            Ts[:] = Ts
            TsFrozen_list.extend(Ts.round(4))
            continue

        count = 0
        for i, t in enumerate(Ts):
            if i <= thawing_start:
                continue
            if t < 0:
                count += 1
            else:
                count = 0  # Reset count when Ts is not negative.
            if count == 7:
                candidate_end = i - 6
                # Accept candidate_end only if it is at least 30 indices after thawing_start.
                if candidate_end - thawing_start >= 30:
                    thawing_end = candidate_end
                    break

        if thawing_end is None:  ##when end day is not 12/31
            thawing_end = len(Ts)

        Ts[thawing_start:thawing_end] = 0

        TsFrozen_list.extend(Ts.round(4))  #Ts series to 4 decimal places

    ddf = tcum_f(TsFrozen_list)
    # print(TsFrozen_list)

    return ddf


# def adjust_DDF_length(DDF, Ts):
#     # filled DDF
#     if len(DDF) < len(Ts):
#         DDF = np.pad(DDF, (0, len(Ts) - len(DDF)), 'constant', constant_values=0)
#     return DDF

def get_FrozenDepth(k, th, DDF, density, swc, L):
    DDF = np.array(DDF)
    swc = np.array(swc)
    z = np.sqrt((2.0 * k * th * DDF ) / (L * density * swc))
    return z

def get_kf(swc_liq, swc_sat, half_sand, BD): ## (Johansen, 1975)
    swc_liq = np.array(swc_liq)
    Sr = swc_liq / swc_sat
    Ke = Sr

    if half_sand > 0.2:
        r0 = 2
    else:
        r0 = 3
    s = np.power(7.7, half_sand) * np.power(r0, 1 - half_sand)

    ksat = np.power(s, 1 - swc_sat) * np.power(0.57, swc_liq) * np.power(2.2, swc_sat - swc_liq)
    kdry = (0.135 * BD + 64.7) / (2700 - 0.947 * BD)
    k = (ksat - kdry) * Ke + kdry
    return k



Data = pd.read_excel("ALT_input.xlsx", sheet_name="Sheet1")

Date = Data.iloc[:, 0]
Ts = Data.iloc[:, 2]
DDF = fDDF(Date, Ts)

th = 86400
L = 3.337 * 10 ** 5
density = 1000

swc = Data.iloc[:, 4]

k = get_kf(swc, 0.5, 0.2, 0.9)

FreezeDepth = get_FrozenDepth(k, th, DDF, density, swc, L)

with open("FreezeDepth0.txt", "w") as file:
    for item in FreezeDepth:
        file.write("%s\n" % item)

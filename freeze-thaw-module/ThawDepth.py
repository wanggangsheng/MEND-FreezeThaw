import numpy as np
import pandas as pd


def get_ThawDepth(k, th, DDT, density, swc, L):
    DDT = np.array(DDT)
    swc = np.array(swc)
    z = np.sqrt((2.0 * k * th * DDT ) / (L * density * swc))
    return z

def tcum(temperatures):
    temperatures = np.array(temperatures)
    sum = 0
    for i, t in enumerate(temperatures):
        sum += t
        temperatures[i] = sum
    return temperatures

def fDDT(date, Ts):
    df = pd.DataFrame({'Date': date, 'Ts': Ts})
    df['Date'] = pd.to_datetime(df['Date'], format='%Y%m%d')
    df['Year'] = df['Date'].dt.year
    df['Month'] = df['Date'].dt.month

    df['Ts'] = df['Ts'].rolling(window=10, min_periods=1, center=True).mean()

    ddt_list = []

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

        if thawing_start is None:  ## when no thawing period is found
            Ts[:] = 0
            ddt_list.extend(Ts.round(4))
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

        if thawing_end is None: ## when end day is not 12/31
            thawing_end = len(Ts)

        # print(thawing_end)

        Ts[Ts < 0] = 0
        Ts[:thawing_start] = 0
        Ts[thawing_start:thawing_end] = tcum(Ts[thawing_start:thawing_end])
        Ts[thawing_end:] = 0

        ddt_list.extend(Ts.round(4))

    return ddt_list

def get_kt(swc_liq, swc_sat, half_sand, BD): ## (Johansen, 1975)
    swc_liq = np.array(swc_liq)
    Sr = swc_liq / swc_sat
    Sr = np.clip(Sr, 1e-6, 1)

    Ke = np.where(Sr > 0.1, np.log10(Sr) + 1, 0.7 * np.log10(Sr) + 1)

    if half_sand > 0.2:
        r0 = 2
    else:
        r0 = 3

    s = np.power(7.7, half_sand) * np.power(r0, 1 - half_sand)
    ksat = np.power(s, 1 - swc_sat) * np.power(0.57, swc_liq) * np.power(2.2, swc_sat - swc_liq)
    kdry = (0.135 * BD + 64.7) / (2700 - 0.947 * BD)
    k = (ksat - kdry) * Ke + kdry
    return k

# def get_kt(swc_liq, swc_sat, sand, clay, fom): ## CLM4.5
#     swc_liq = np.array(swc_liq)
#     Sr = swc_liq / swc_sat
#     Ke = np.log10(Sr) + 1
#
#     BD = 2700*(1-swc_sat)
#     kdry_min = (0.135 * BD + 64.7) / (2700 - 0.947 * BD)
#     kdry = (1-fom) * kdry_min + fom * 0.05
#
#     ks_min = (8.8 * sand + 2.92 * clay) / (sand + clay)
#     ks = (1-fom)*ks_min + fom * 0.25
#     ksat = np.power(ks, 1 - swc_sat) * np.power(0.57, swc_liq) * np.power(2.2, swc_sat - swc_liq)
#
#     k = (ksat - kdry) * Ke + kdry
#     return k


Data = pd.read_excel("ALT_input.xlsx", sheet_name="Sheet1")

Date = Data.iloc[:, 0]
Ts = Data.iloc[:, 2]
DDT = fDDT(Date, Ts)

# with open("DDT.txt", "w") as file:
#     for item in DDT:
#         file.write("%s\n" % item)

th = 86400
L = 3.337 * 10 ** 5
density = 1000

# swc = 0.28
swc = Data.iloc[:, 4]

k = get_kt(swc, 0.5, 0.2, 0.9)

# k = 1.07   ##  W/m degC (Kurylyk, 2015, Permafrost and Periglacial Processes, Table1)
# k = 2.5    ##   W/m degC (Wei, 2024, Pedosphere, Table 2, Beiluhe_meadow)

ThawDepth = get_ThawDepth(k, th, DDT, density, swc, L)
with open("ThawDepth.txt", "w") as file:
    for item in ThawDepth:
        file.write("%s\n" % item)

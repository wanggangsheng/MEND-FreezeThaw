import numpy as np
import pandas as pd

def frozendepth1(frozen_data):  ##frozendepth1: the penetration depth keeps unchanged until the next frozen depth = 0
    frozen_data = np.array(frozen_data)
    for i, t in enumerate(frozen_data[:-1]):
        if t > 0 and frozen_data[i+1] == 0:
            frozen_data[i+1] = frozen_data[i]

    return frozen_data


def get_ALT(thaw_data, frozen_data):
    thaw_data = np.array(thaw_data)
    frozen_data = np.array(frozen_data)

    start = []
    end = []

    for i in range(1, len(thaw_data) - 1):
        if thaw_data[i] > 0:
            # Define the two conditions for the start index.
            cond1 = frozen_data[i - 1] > thaw_data[i - 1] and frozen_data[i + 1] < thaw_data[i + 1]
            cond2 = frozen_data[i - 1] > thaw_data[i - 1] and thaw_data[i + 1] == 0

            # If either condition is met:
            if cond1 or cond2:
                # Avoid marking a start index that is too close to the previous one
                if len(start) > 0 and i - start[-1] < 100:
                    continue
                start.append(i)
        elif thaw_data[i] == 0:
            # Check for the end condition when thaw_data is zero.
            if frozen_data[i - 2] == frozen_data[i - 1] > 0 and frozen_data[i + 1] > frozen_data[i]:
                # Avoid marking an end index too close to the previous one.
                if len(end) > 0 and i - end[-1] < 100:
                    continue
                end.append(i + 1)

    print(start)
    print(end)

    # Set the values in the determined intervals to 0.
    for s, e in zip(start, end):
        frozen_data[s:e] = 0
    for s, e in zip(start, end):
        thaw_data[s:e] = 0

    thaw_data = np.round(thaw_data, 4)
    frozen_data = np.round(frozen_data, 4)

    ALT = pd.DataFrame({'Thaw': thaw_data, 'Frozen': frozen_data})
    return ALT


Data = pd.read_excel("ALT_input.xlsx", sheet_name="Sheet1")
Thawing = Data.iloc[:, 7]
Freezing = Data.iloc[:, 8]

frozendepth = frozendepth1(Freezing)
with open("frozendepth1.txt", "w") as file:
    for item in frozendepth:
        file.write("%s\n" % item)

ALT = get_ALT(Thawing, frozendepth)
df = pd.DataFrame(ALT)
df.to_excel("ALT_result.xlsx")


import numpy as np
import pandas as pd

def thawdepth1(thaw_datas):  ##thawdepth1: the penetration depth keeps unchanged until next thawdepth = 0
    thaw_datas = np.array(thaw_datas)
    for i, t in enumerate(thaw_datas[:-1]):
        if t > 0 and thaw_datas[i+1] == 0:
            thaw_datas[i+1] = thaw_datas[i]

    return thaw_datas

def freezeDepth(thaw_data, frozen_data):
    thaw_data = np.array(thaw_data)
    frozen_data = np.array(frozen_data)

    start = []
    end = []

    for i in range(1, len(thaw_data)-1):
        if frozen_data[i] > 0:
            cond1 = frozen_data[i-1] < thaw_data[i-1] and frozen_data[i+1] > thaw_data[i+1]
            cond2 = frozen_data[i-1] < thaw_data[i-1] and frozen_data[i + 1] == 0

            # If either condition is met:
            if cond1 or cond2:
                # Avoid marking a start index that is too close to the previous one
                if len(start) > 0 and i - start[-1] < 100:
                    continue
                start.append(i)
        elif frozen_data[i] == 0:
            if frozen_data[i-1] > 0 and frozen_data[i+1] == 0:
                if len(end) > 0 and i - end[-1] < 100:
                    continue
                end.append(i)

    del end[0]
    print(start)
    print(end)

    for s, e in zip(start, end):
        frozen_data[s:e] = 0
    for s, e in zip(start, end):
        thaw_data[s:e] = 0

    ALT = pd.DataFrame({'Thaw': thaw_data, 'Frozen': frozen_data})
    return ALT

# ========================================================================
# Process selected sheets
# ========================================================================

# Define input and output Excel file names.
input_file = "ALT_input.xlsx"
output_file = "ALT_result_permafrost.xlsx"

# Permafrost sites: 4
selected_sheets = ["Beiluhe","Yakou","DSL","Muztagh"]

# Load the Excel file.
xls = pd.ExcelFile(input_file)

# Initialize a dictionary to store modified DataFrames.
result_dict = {}

# Loop through only the selected sheets.
for sheet in selected_sheets:
    if sheet not in xls.sheet_names:
        print(f"Sheet {sheet} not found in the workbook, skipping.")
        continue

    # Read the current sheet.
    Data = pd.read_excel(xls, sheet_name=sheet)

    Thawing = Data.iloc[:, 3]
    Freezing = Data.iloc[:, 4]

    thawdepth = thawdepth1(Thawing)
    ALT = freezeDepth(thawdepth, Freezing)

    result_dict[sheet] = ALT

# Write the modified DataFrames to a new Excel file.
with pd.ExcelWriter(output_file) as writer:
    for sheet_name, df in result_dict.items():
        df.to_excel(writer, sheet_name=sheet_name, index=False)

print(f"Processing complete. The updated file is saved as {output_file}.")


# Data = pd.read_excel("ALT_input.xlsx", sheet_name="Muztagh")
# Thawing = Data.iloc[:, 3]
# Freezing = Data.iloc[:, 4]
#
# thawdepth1 = thawdepth1(Thawing)
# with open("thawdepth.txt", "w") as file:
#     for item in thawdepth1:
#         file.write("%s\n" % item)
#
# ALT = freezeDepth(thawdepth1, Freezing)
# df = pd.DataFrame(ALT)
# df.to_excel("ALT_result.xlsx")

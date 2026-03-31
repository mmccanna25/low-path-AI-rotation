#Script to parse GenoFlu metadata
import pandas as pd
import re

# Load file
df = pd.read_excel("parsed_genoflu_results.xlsx", engine="openpyxl")

def extract_year(strain):
    match = re.search(r"(20\d{2})", str(strain))
    if match:
        return int(match.group(1))
    return None


df["year"] = df["Strain"].apply(extract_year)

df = df[df["year"] >= 2022]	

df.to_excel("parsed_genoflu_results_2.xlsx", index=False)
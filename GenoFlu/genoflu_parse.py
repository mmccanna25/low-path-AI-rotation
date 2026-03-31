#Script to parse GenoFlu metadata
import pandas as pd

# Load file
df = pd.read_excel("genoflu_results.xlsx", engine="openpyxl")


segments = ["ha", "pb2", "pb1", "pa", "np", "na", "m1", "ns1"] 

for seg in segments:
	df[seg] = None
	
def parse_segments(segment_string):
	if pd.isna(segment_string):
		return{}
		
	parsed = {}
	
	items = segment_string.split(",")
	
	for item in items:
		seg, geno = item.strip().split(":")
		parsed[seg] = geno
		
	return parsed
	
parsed_segments = df["Genotype List Used, >=98.0%"].apply(parse_segments)

for i, seg_dict in enumerate(parsed_segments):
	for seg in seg_dict:
		df.loc[i, seg] = seg_dict[seg]
		
def extract_year(strain):
    match = re.search(r"(20\d{2})", str(strain))
    if match:
        return int(match.group(1))
    return None


df["year"] = df["Strain"].apply(extract_year)

df = df[df["year"] >= 2022]		
		
df.to_excel("parsed_genoflu_results_2.xlsx", index=False)

print(df[["Strain","PB2", "PB1", "PA", "HA", "NP", "NA", "MP", "NS"]].head())



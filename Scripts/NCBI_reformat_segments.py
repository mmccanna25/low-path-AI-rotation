
# This script is to reformat NCBI data to proper format for Nextstrain. 
#! usr/bin/env python
import Bio
from Bio import SeqIO
import os
import re

# Open folder with all raw fasta files from NCBI and make an output folder called "data"
input_folder = "raw_fastas"
output_folder = "data"
os.makedirs(output_folder, exist_ok=True)

def normalize_date(date):
    if not date or date == "?" or date.strip() == "":
       return None
    parts = str(date).split("-")
    # Check that first part is a valid 4-digit year
    year = parts[0]
    if not year.isdigit() or len(year) != 4:
        return None 
    parts += ["01", "01"]
    return "-".join(parts[:3])

    
#def normalize_genotype(genotype):
    #genotype_1 = genotype.split()[0]
    #genotype_2 = genotype_1.rstrip(")")
    #str(genotype_2)
    #return genotype_2

countries_dict = {"Canda":"Canada","CA":"Canada"}
def correct_countries(country): 
    if country in countries_dict: 
        correct_country = countries_dict[country]
    else: 
        correct_country = country
        return correct_country
    
for filename in os.listdir(input_folder):
    #if not filename.endswith(".fasta"):
        #continue    
	segment = filename.replace("input_", "").replace(".fasta", "")
	input_path = os.path.join(input_folder, filename)
	output_path = os.path.join(output_folder, f"{segment}.fasta")

# Keep track of how many times each strain name appears
	strain_counter = {}

# Using BioSeq module. Sequence 
	with open(output_path, "w") as OutFile:
		for seq in SeqIO.parse(input_path, "fasta"):
			header = seq.description
			string_seq = str(seq.seq)
			header = seq.description
    
    # Pulling out strain name
			try:
				strain_name = header.split("|")[1].split("(")[1]
			except IndexError:
				strain_name = header.split("|")[1]
			no_spaces = strain_name.replace(" ", "")
			no_apostrophes = no_spaces.replace("'", "")
			no_slashes = no_apostrophes.replace("/", "_")
    
    # Make strain name unique by appending a number _1 to _8
			 #count = strain_counter.get(no_slashes, 0) + 1
			 #strain_counter[no_slashes] = count
			 #unique_strain_name = f"{no_slashes}_{count}"
    
    # Pull out genotype
			#genotype = header.split("|")[1].split("(")[2]
			subtype = header.split("|")[-16]
			match = re.search(r'(H\d+)(N\d+)', subtype)
			if match:
				ha_type = match.group(1)
				na_type = match.group(2)
			else:
				ha_type = "?"
				na_type = "?"
    
    # Removed space from end of acc numbers to keep spacing consistent throughout header. 
			accession_number = header.split("|")[0]
			clean_accession_number = accession_number.rstrip()
    
    # Collection date, any missing data will be replaced with X.
			date = header.split("|")[-2]
			normalized_date = normalize_date(date)
			if normalized_date is None:
				continue

    # All sequences are from North America. Most from USA, but some from Canada and Mexico. 
			country = header.split("|")[-4]
			state = header.split("|")[-9]
			#print(state)
    
    #Where this sample was collected/processed.
			collection_institution = header.split("|")[-5]
			clean_collection_institution = collection_institution.lstrip("on behalf of")
			#print(normalized_date)
    # Authors
			authors = header.split("|")[-6]
    # Segment
			#SEGMENTS = ["HA", "PB2", "PB1", "PA", "NP", "NA", "M1", "NS1"]
			
    # Entire reformatted header 
			cleaned_data = ">" + (no_slashes + "\n" + str(seq.seq)+ "\n")
			#"avian_flu" + "|" + subtype + "|" + ha_type + "|" + na_type + "|" + clean_accession_number + "|" + normalized_date + "|" + country + "|" + state + 
			
		
			OutFile.write(cleaned_data + "\n")
	
			print(f"Finished {segment}")

#print("All segments processed successfully.")

#raw_fastas.close()
#data.close()

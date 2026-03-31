import pandas as pd
import os
import sys
import numpy as np
import re

def fasta_to_df(filename_align):
    
    fasta_data = []
    
    with open(filename_align) as f:
        header = ""
        sequence = ""
        for line in f:
            if line.startswith(">"):
                if header != "":
                    fasta_data.append({"header": header, "sequence": sequence})
                header = line.strip() 
                sequence = ""
            else:
                sequence += line.strip()
        fasta_data.append({"header": header, "sequence": sequence}) # last line
            
    return pd.DataFrame(fasta_data)
    
def fasta_writer(path, filename, df):
        
    try:  
        os.mkdir(path)

    except OSError as error:
        pass

    with open(f"{path}{filename}", "w") as f:
        for index, row in df.iterrows():
            f.write(f"{row['header']}\n")
            f.write(f"{row['sequence']}\n")




#the purpose of this function is to remove duplicates by keeping the longest sequence
#while also keeping the most complete date
#this is because different researchers sometimes upload the same strain but the date 
#will be incomplete in one vs the other

#by default, it also calls standardize_dates which makes sure all strains ACROSS fasta files
#have the most complete date associated with each strain

def fastaDeDupe(list_of_genes, input_path, output_path):
    
    genes = list_of_genes

    for gene in genes: #make sure your file names formatted as h3nx_[gene}.fasta
        
        df = fasta_to_df(f"{input_path}{gene}.fasta")
        
        df['strain'] = df['header'].str.split("|").str[0].str.lower()
        df['date'] = df['header'].str.split("|").str[6]

        # to double check dupes were taken out
        # duplicated_strains = df[df.duplicated(subset="strain")][['strain','sequence']]
        # duplicated_strains.strain.unique()
        
        # group by sequence length and date completeness, it keeps the longest sequence and the 
        # most complete date
        temp_df = df.groupby(['strain']).agg({
            "sequence": lambda s: max(s, key=len),
            "date": lambda s: max(s.str.replace("XX", ""), key=len)
        })
        
        new_df = temp_df.merge(right=df, on=["strain", "sequence"], how="inner", suffixes=["", "_OLD"])
         
        new_df["header"]= new_df.apply(lambda x: x['header'].replace(str(x['date_OLD']), str(x['date'])), axis=1)
        
        new_df = new_df.loc[:,~new_df.columns.str.endswith('_OLD')]
        
        #if the date and sequence are the same between duplicates, it wont drop it above
        #this line will make sure ALL duplicates are finally dropped
        new_df.drop_duplicates(subset=['strain'], keep='first', inplace=True, ignore_index=True)
        
        fasta_writer(f"{output_path}deduped/", f"{gene}.fasta", new_df)
        
    standardize_dates(list_of_genes, f"{output_path}deduped/", f"{output_path}consistent/") 
    
    
def standardize_dates(list_of_genes,input_path, output_path):
    
    genes = list_of_genes
    
    df = pd.DataFrame()

    for gene in list_of_genes:
        gene_df = fasta_to_df(f"{input_path}{gene}.fasta")
        gene_df["gene"] = gene
        df = pd.concat([df, gene_df], ignore_index=True)

    df['strain'] = df['header'].str.split("|").str[0].str.lower()
    df['date'] = df['header'].str.split("|").str[6].str.replace("XX", "")
    df['dateX'] = df['header'].str.split("|").str[6]

    df['new_date'] = df.groupby('strain')['date'].transform('max')

    df['new_date'] = df['new_date'].str.replace(r'--', '-XX-XX', regex=True)
    df['new_date'] = df['new_date'].str.replace(r'-$', '-XX', regex=True)

    df['header'] =  df.apply(lambda x: x['header'].replace(str(x['dateX']), str(x["new_date"])), axis=1)

    for gene in list_of_genes:
        gene_df = df[df['gene'] == gene]
        fasta_writer(output_path, f"{gene}.fasta", gene_df)


list_of_genes = ["ha", "pb1", "pb2","pa","m1","np","na","ns1"]

input_path = "data/"
output_path = "data_deduped/"

if not os.path.exists(output_path):
	os.makedirs(output_path)
else:
	pass


fastaDeDupe(list_of_genes, input_path, output_path)
standardize_dates(list_of_genes,input_path, output_path)

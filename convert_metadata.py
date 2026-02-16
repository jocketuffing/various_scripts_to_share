#!/usr/bin/env python3

import sys
from Bio import SeqIO
import pandas as pd

conversion = {
    "isolate_id": "Isolate_Id",
    "date": "Collection_Date",
    "location": "Location",
    "host": "Host",
    "domestic_status": "Domestic_Status",
    "subtype": "Subtype"
}


default_values = {
    "virus" : "avian_flu"
}

headers = ['isolate_id','date','region','country','division','location','host','domestic_status','subtype']
#>A/duck/Minnesota/1525/1981|avian_flu|CY014726|1981-10-17|north_america|usa|minnesota|minnesota|minnesota|?|?

#Isolate_Id	PB2 Segment_Id	PB1 Segment_Id	PA Segment_Id	HA Segment_Id	NP Segment_Id	NA Segment_Id	MP Segment_Id	NS Segment_Id	HE Segment_Id	P3 Segment_Id	Isolate_Name	Subtype	Genotype	Lineage	Clade	Pathogenicity	Passage_History	Location	Host	Isolate_Submitter	Submitting_Sample_Id	Publication	Originating_Sample_Id	Collection_Date	Note	Update_Date	Submission_Date	Antigen_Character	Animal_Vaccin_Product	Adamantanes_Resistance_geno	Oseltamivir_Resistance_geno	Zanamivir_Resistance_geno	Peramivir_Resistance_geno	Other_Resistance_geno	Adamantanes_Resistance_pheno	Oseltamivir_Resistance_pheno	Zanamivir_Resistance_pheno	Peramivir_Resistance_pheno	Other_Resistance_pheno	Host_Age	Host_Age_Unit	Host_Gender	Patient_Status	Zip_Code	Outbreak	Pathogen_Test_Info	Is_Vaccinated	Human_Specimen_Source	Animal_Specimen_Source	Animal_Health_Status	Domestic_Status	PMID
#EPI_ISL_20349270	EPI5082009|H5N1	EPI5082011|H5N1	EPI5082012|H5N1	EPI5082015|H5N1	EPI5082022|H5N1	EPI5082023|H5N1	EPI5082032|H5N1	EPI5082034|H5N1			A/Gull billed tern /Uganda-MUWRP/ 2024200662 /2024H5N1	A / H5N1	Not assigned		EA_nonGsGD	HPAI		Africa / Uganda / Wakiso District / Lutembe bay	Gull	Godfrey Wokorach (Muni University / Biology)	A/Gull billed tern /Uganda-MUWRP/ 2024200662 /2024H5N1		A/Gull billed tern /Uganda-MUWRP/ 2024200662 /2024H5N1	2024-12-13		2026-02-03	2026-02-03			Unknown	Unknown	Unknown	Unknown	Unknown	Unknown	Unknown	Unknown	Unknown	Unknown		Y								Cloacal swab	Healthy	Wild	

#>A/turkey/Italy/26VIR829-1/2026 | EPI_ISL_20356144 | HA | EPI5108286

def main():
    if len(sys.argv) != 4:
        print(f"Usage: {sys.argv[0]} <input.fasta> <input.xls> <output.fasta>")
        sys.exit(1)

    infile = sys.argv[1]
    infile_metadata = sys.argv[2]
    outfile = sys.argv[3]

    df_metadata = pd.read_excel(infile_metadata) #,index_col='Isolate_Id')
    df_metadata.drop_duplicates(subset='Isolate_Name',inplace=True)
    df_metadata.set_index('Isolate_Name',inplace=True)

    location_level = ['region','country','division','location']

    df_location_info = df_metadata['Location'].str.split('\s?/\s?', n=4, expand=True)

    df_metadata[location_level] = ""

    i = 0
    for column in df_location_info.columns:
        if i >= len(location_level):
            break

        df_metadata[location_level[i]] = df_location_info[column]
        i += 1

    seen = set()
    unique_records = []

    df_metadata.fillna('?',inplace=True)


    for record in SeqIO.parse(infile, "fasta"):
        seq_id = str(record.id)

        seq_id = seq_id.replace("Cote-d'ivoire","Cote-d ivoire")
        
        
        # Only keep the FIRST occurrence
        if seq_id not in seen and seq_id in df_metadata.index:

            new_record_id = [seq_id,'avian_flu']

            for header in headers:
                if header in df_metadata.columns:
                    new_record_id.append(df_metadata.loc[seq_id,header])
                else:
                    new_record_id.append(df_metadata.loc[seq_id,conversion[header]])

            #print('\t'.join(new_record_id))
            record.id = '|'.join(new_record_id)
            #A/duck/Minnesota/1525/1981	avian_flu	CY014726	10/09/1983	North America	Usa	Minnesota	Minnesota	Minnesota	?	h5n1
            #A/turkey/Italy/26VIR829-1/2026  avian_flu       EPI_ISL_20356144        2026-01-31      Europe  Italy   ?       ?       Turkey      ?       A / H5N1
            seen.add(seq_id)
            unique_records.append(record)

    # Write output
    SeqIO.write(unique_records, outfile, "fasta")

    print(f"Done. Kept {len(unique_records)} unique sequences.")

if __name__ == "__main__":
    main()

#

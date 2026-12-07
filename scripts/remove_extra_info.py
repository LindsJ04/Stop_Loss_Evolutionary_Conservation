import pandas as pd
correct_genes = open('./hg38/multiz100way/maf/stop_loss_gene_list.txt', 'r')

extracted_genes_info =  pd.read_csv('stop_loss_info_from_gene.txt', sep='\t', header=None)

#print(extracted_genes_info[extracted_genes_info.columns[1]])

names_listed = list(correct_genes)

correct_cleaned_names = []

for extra_stuff in names_listed:
  cleaned_names = extra_stuff.strip()
  correct_cleaned_names.append(cleaned_names)

correct_obtained_list = []  
for obtained in extracted_genes_info[extracted_genes_info.columns[1]]:
  cleaned_obtained = obtained.strip()
  correct_obtained_list.append(cleaned_obtained)
  
no_duplicate_list = []

for obtained_gene in correct_obtained_list:
  if obtained_gene in correct_cleaned_names:
    if obtained_gene not in no_duplicate_list:
      no_duplicate_list.append(obtained_gene)
    else:
      pass
  
  else:
    pass

#print(extracted_genes_info.head())    
#print(len(no_duplicate_list))
'''if 'NM_013382' in correct_cleaned_names:
  print('Here')'''

'''for missing in correct_cleaned_names:
  if missing not in no_duplicate_list:
    print(missing)'''
    
correct_gene_df = pd.DataFrame(columns=extracted_genes_info.columns)
    
for usable in no_duplicate_list:
  gene_info = extracted_genes_info.loc[extracted_genes_info[1] == usable].iloc[0]
  
  correct_gene_df = correct_gene_df.append(gene_info)
    
#print(correct_gene_df.iloc[1])

correct_gene_df.to_csv('correct_gene_info_df.txt',sep='\t',index=False, encoding='utf-8')
import pandas as pd
from Bio import SeqIO
import random

import os


def protein_train_test_split(sequences_fasta='Train/train_sequences.fasta',
                              terms_tsv='Train/train_terms.tsv', 
                              test_size=0.3,  
                              seed=42,
                              output_dir = 'Split_data'):
    
    
    all_terms = pd.read_csv('Train/train_terms.tsv', sep='\t')

    proteins_from_fasta = list(all_terms['EntryID'].value_counts().index)
    
    elems_to_test_set = int(len(proteins_from_fasta) * test_size // 1)

    random.seed(seed)
    random.shuffle(proteins_from_fasta)

    test_ids = proteins_from_fasta[:elems_to_test_set]
    train_ids = proteins_from_fasta[elems_to_test_set:]

    paths = {
        'train_fasta': os.path.join(output_dir, 'train.fasta'),
        'test_fasta': os.path.join(output_dir, 'test.fasta'),
        'train_terms': os.path.join(output_dir, 'train_terms.tsv'),
        'test_terms': os.path.join(output_dir, 'test_terms.tsv')
        }
    
    os.makedirs(output_dir, exist_ok=True)
    with open(paths['train_fasta'], 'w') as f_train, open(paths['test_fasta'], 'w') as f_test:
        for record in SeqIO.parse(sequences_fasta, 'fasta'):
            entry_id = record.id.split('|')[1]

            if entry_id in test_ids:
                SeqIO.write(record, f_test, 'fasta')
            if entry_id in train_ids:
                SeqIO.write(record, f_train, 'fasta')

    all_terms[all_terms['EntryID'].isin(test_ids)].to_csv(paths['test_terms'], sep='\t', index=False)
    all_terms[all_terms['EntryID'].isin(train_ids)].to_csv(paths['train_terms'], sep='\t', index=False)

    return paths

if __name__ == '__main__':
    pass
import sys
import pandas as pd

inFile  = sys.argv[1]           # IPR, function tab-delimited file
outFile = sys.argv[2]
df = pd.read_csv(inFile, sep='\t', names=['InterPro_ID', 'Description'])

def classify(desc):
    desc = desc.lower()
    if any(k in desc for k in ('transcription', 'dna-binding', 'chromatin', 'mediator complex')):
        return 'Transcription Factor'
    if any(k in desc for k in ('glycoside hydrolase', 'glycosyl hydrolase', 'chitinase', 'glucanase')):
        return 'Glycoside Hydrolase (GH)'
    if any(k in desc for k in ('kinase', 'phosphatase')):
        return 'Kinase/Phosphatase'
    if any(k in desc for k in ('ribosomal', 'translation')):
        return 'Ribosomal/Translation'
    if any(k in desc for k in ('autophagy', 'vesicle', 'fusion')):
        return 'Autophagy/Cellular Process'
    if any(k in desc for k in ('ubiquitin', 'sumo', 'proteasome')):
        return 'Ubiquitin/Proteasome'
    if any(k in desc for k in ('duf', 'unknown', 'uncharacterized')):
        return 'Unknown/DUF'
    if any(k in desc for k in ('transporter', 'channel', 'permease')):
        return 'Transporter/Channel'
    if any(k in desc for k in ('cytoskeleton', 'tubulin', 'actin', 'kinesin', 'dynein')):
        return 'Cytoskeleton'
    if any(k in desc for k in ('helicase', 'ligase', 'polymerase', 'endonuclease','nucleic acid', 'ribonuclease')):
        return 'Nucleic Acid Processing'
    if any(k in desc for k in ('peptidase', 'protease')):
        return 'Protease/Peptidase'
    if any(k in desc for k in ('chaperone', 'folding')):
        return 'Protein Folding/Chaperone'
    if any(k in desc for k in ('cell wall', 'lectin', 'membrane protein', 'peptidoglycan')):
        return 'Cell Wall/Binding'
    if any(k in desc for k in ('oxidase', 'reductase', 'dehydrogenase', 'synthase','transferase', 'hydrolase', 'phosphorylase')):
        return 'Other Enzymes'
    return 'Other'

df['Functional_Group'] = df['Description'].apply(classify)
df.to_csv('outFile', index=False)

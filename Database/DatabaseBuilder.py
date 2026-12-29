# DatabaseBuilder, build MetaRanker database from raw DB
# Author: Zhenyu Guo

# Main process:
# 1.remove redundancy in ARG, MGE, VF;
# 2.remove overlap ARG in VF;
# 3.remove overlap VF, ARG in MGE;
# 4.rename fasta sequences and extract gene name to `ranker_blastdb_seqname_length.tsv`

# Required tools (need to be installed in system):
# cd-hit
# blastn (ncbi-blast+)

import os
import subprocess
import pandas as pd

NUM_THREAD = 24
f_criteria_nucl = 'identity>=85 & cover_len>=75'
Cdhit_identity = 0.85
Seq_minLen = 75
Seq_maxLen = 100000
Program_Dir_Path = os.path.dirname(os.path.abspath(__file__))

raw_ARG_fasta = f"{Program_Dir_Path}/raw/CARD.fasta"
raw_MGE_fasta = f"{Program_Dir_Path}/raw/MGE.fasta"
raw_VF_fasta = f"{Program_Dir_Path}/raw/VFDB.fasta"
Category_Fname_CARD = f"{Program_Dir_Path}/raw/aro_index.tsv"
Category_Fname_VFDB = f"{Program_Dir_Path}/raw/VFs.tsv"

Tmp_path = f"{Program_Dir_Path}/temp"
Tmp_fasta_path = f"{Tmp_path}/fasta"
Tmp_M8_path = f"{Tmp_path}/output_M8"

lenfilter_ARG_fasta = f"{Tmp_fasta_path}/lenfilter.CARD.fasta"
lenfilter_MGE_fasta = f"{Tmp_fasta_path}/lenfilter.MGE.fasta"
lenfilter_VF_fasta = f"{Tmp_fasta_path}/lenfilter.VFDB.fasta"
lenfilter_exclude_ARGfasta = f"{Tmp_fasta_path}/lenfilter.exclude.CARD.fasta"
lenfilter_exclude_MGE_fasta = f"{Tmp_fasta_path}/lenfilter.exclude.MGE.fasta"
lenfilter_exclude_VF_fasta = f"{Tmp_fasta_path}/lenfilter.exclude.VFDB.fasta"

cdhit_ARG_fasta = f"{Tmp_fasta_path}/cdhit.CARD.fasta"
cdhit_MGE_fasta = f"{Tmp_fasta_path}/cdhit.MGE.fasta"
cdhit_VF_fasta = f"{Tmp_fasta_path}/cdhit.VFDB.fasta"

renamed_cdhit_ARG_fasta = f"{Tmp_fasta_path}/renamed_cdhit.CARD.fasta"
renamed_cdhit_MGE_fasta = f"{Tmp_fasta_path}/renamed_cdhit.MGE.fasta"
renamed_cdhit_VF_fasta = f"{Tmp_fasta_path}/renamed_cdhit.VFDB.fasta"

blast_query_ARG = renamed_cdhit_ARG_fasta
blast_query_MGE = renamed_cdhit_MGE_fasta

blast_db_ARG = renamed_cdhit_ARG_fasta
blast_db_VF = renamed_cdhit_VF_fasta

blast_output_ARG_VF = f"{Tmp_M8_path}/out.blastn.cdhit_CARD.cdhit_VFDB.tsv"
blast_output_MGE_ARG = f"{Tmp_M8_path}/out.blastn.cdhit_MGE.cdhit_CARD.tsv"
blast_output_MGE_VF = f"{Tmp_M8_path}/out.blastn.cdhit_MGE.cdhit_VFDB.tsv"

filtered_blast_output_ARG_VF = f"{Tmp_M8_path}/sf_out.blastn.cdhit_CARD.cdhit_VFDB.tsv"
filtered_blast_output_MGE_ARG = f"{Tmp_M8_path}/sf_out.blastn.cdhit_MGE.cdhit_CARD.tsv"
filtered_blast_output_MGE_VF = f"{Tmp_M8_path}/sf_out.blastn.cdhit_MGE.cdhit_VFDB.tsv"

masked_ARG_fasta = f"{Tmp_fasta_path}/masked_cdhit_CARD.fasta"
masked_MGE_fasta = f"{Tmp_fasta_path}/masked_cdhit_MGE.fasta"

corrected_ARG_fasta = f"{Tmp_fasta_path}/corrected_cdhit_CARD.fasta"
corrected_MGE_fasta = f"{Tmp_fasta_path}/corrected_cdhit_MGE.fasta"
# corrected_VF_fasta = f"{Tmp_fasta_path}/corrected_cdhit_VFDB.fasta"
corrected_VF_fasta = renamed_cdhit_VF_fasta

final_db_path = f"{Program_Dir_Path}/ranker_db"
final_db_fasta_path = f"{final_db_path}/db_fasta"
final_ARG_fasta = f"{final_db_fasta_path}/CARD.fasta"
final_MGE_fasta = f"{final_db_fasta_path}/MGE.fasta"
final_VF_fasta = f"{final_db_fasta_path}/VFDB.fasta"
seqname_lendict_fname = f"{final_db_path}/ranker_blastdb_metadata.tsv"


def readFastaFile(fname: str) -> dict:
    f1 = open(fname, 'r')
    seq_dict = {}
    # num_seq = 0
    for line in f1:
        if line[0] == '>':
            seq_name = line[1:-1]
            seq_dict[seq_name] = ""
            # num_seq += 1
        elif line == '\n' or line[0] == '#':
            pass
        else:
            seq_dict[seq_name] = seq_dict[seq_name] + line[:-1]
    f1.close()
    #print(num_seq)
    return seq_dict

def writeFastaFromDict(fasta_dict: dict, outname: str) -> None:
    f2 = open(outname, 'w')
    for seqname in fasta_dict:
        f2.write(">{}\n".format(seqname))
        seq = fasta_dict[seqname].upper()
        
        sep_seqLS = []
        row_seqlen_max = 80
        while len(seq) >= row_seqlen_max:
            sep_seqLS.append(seq[:row_seqlen_max])
            seq = seq[row_seqlen_max:]
        if len(seq) > 0:
            sep_seqLS.append(seq)
        for sep_seq in sep_seqLS:
            f2.write(sep_seq+'\n')
    f2.close()


def FilterFastaByLen(fasta_fname: str, outname: str, outname_exclude: str, minlen=75, maxlen=100000) -> None:
    fasta_dict = readFastaFile(fasta_fname)
    out_fasta_dict = {}
    out_exclude_fasta_dict = {}
    for seqname in fasta_dict:
        seq = fasta_dict[seqname]
        seqlen = len(seq)
        if seqlen >= minlen and seqlen <= maxlen:
            out_fasta_dict[seqname] = seq
        else:
            out_exclude_fasta_dict[seqname] = seq
    writeFastaFromDict(out_fasta_dict, outname)
    writeFastaFromDict(out_exclude_fasta_dict, outname_exclude)
    print(f"LenFilter: {outname}: {len(out_fasta_dict)}")

def RemoveSpace(fname, outname):
    fasta_dict = readFastaFile(fname)
    out_fasta_dict = {}
    for seqname in fasta_dict:
        # new_seqname = seqname.rsplit(' ', 1)[0].replace(' ', '_')
        new_seqname = seqname.strip().replace(' ', '##')
        new_seq = fasta_dict[seqname].replace(' ', '')
        out_fasta_dict[new_seqname] = new_seq
    writeFastaFromDict(out_fasta_dict, outname)
    print(f"Cdhit: {outname}: {len(out_fasta_dict)}")

def FilterM8(M8file: str, outname: str, criteria: str=None) -> None:
    column_index = ['query_ID', 'target_ID', 'identity', 'cover_len', 'not_match', 'gap', 'start_query', 'end_query', 'start_target', 'end_target', 'evalue', 'score']
    # outname = os.path.join(filtered_path, "sfa_"+os.path.basename(M8file))
    sheet = pd.read_csv(M8file, sep='\t', header=None, names=column_index)
    if criteria != None:
        sheet = sheet.query(criteria)
    sheet = sheet.sort_values(by='score', ascending=False)
    
    # newsheet = pd.DataFrame(columns=column_index)
    # groupmax_name_list = []
    # for i in range(len(sheet.index)):
    #     groupmax_name = sheet.loc[sheet.index[i], 'query_ID']
    #     if groupmax_name not in groupmax_name_list:
    #         groupmax_name_list.append(groupmax_name)
    #         row = sheet.iloc[i]
    #         newsheet = pd.concat([newsheet, row.to_frame().T], ignore_index=True)
    # sheet = newsheet
    
    sheet.to_csv(outname, columns=column_index, index=False, header=True, mode='w', sep='\t')

def MaskFastaSeqByPos(fasta_fname: str, M8_fname: str, outname: str) -> None:
    # column_index = ['query_ID', 'target_ID', 'identity', 'cover_len', 'not_match', 'gap', 'start_query', 'end_query', 'start_target', 'end_target', 'evalue', 'score']
    sheet = pd.read_csv(M8_fname, sep='\t')
    # sheet.set_index('query_ID', inplace=True)
    cut_pos_dict = {seqname:[] for seqname in sheet['query_ID']}
    for idx in sheet.index:
        query_ID = sheet.iloc[idx]['query_ID']
        start_pos = sheet.iloc[idx]['start_query']
        end_pos = sheet.iloc[idx]['end_query']
        cut_pos_dict[query_ID].append(sorted([int(start_pos), int(end_pos)]))
    
    fasta_dict = readFastaFile(fasta_fname)
    out_fasta_dict = {}
    
    changed_seqs = 0
    for seqname in fasta_dict:
        seq = fasta_dict[seqname]
        if seqname in cut_pos_dict:
            for cut_pos_list in cut_pos_dict[seqname]:
                start_pos = cut_pos_list[0] - 1
                end_pos = cut_pos_list[1]
                masked_seq = '-' * (end_pos - start_pos)
                seq = "".join([seq[:start_pos], masked_seq, seq[end_pos:]])
            changed_seqs += 1
        # if len(seq) >= minlen:
        out_fasta_dict[seqname] = seq
    writeFastaFromDict(out_fasta_dict, outname)
    print(f"MaskSeqNum: {outname}: {changed_seqs}")

def CutMaskedSeq(fasta_fname: str, outname: str, minlen=75):
    fasta_dict = readFastaFile(fasta_fname)
    out_fasta_dict = {}
    for seqname in fasta_dict:
        seq = fasta_dict[seqname]
        seq = seq.replace('-', '')
        if len(seq) >= minlen:
            out_fasta_dict[seqname] = seq
    writeFastaFromDict(out_fasta_dict, outname)
    print(f"Retained: {outname}: {len(out_fasta_dict)}")

def seprGeneCateName_MGE(old_name_raw: str) -> list:
    old_name_list = old_name_raw.split('|', 1)
    if len(old_name_list) == 2:
        old_type, old_name = old_name_list[0], old_name_list[1]
        if old_type == 'IS':
            name_ls = old_name.rsplit('_', 2) + [old_type, '']
            if name_ls[2] == 'unknown':
                name_ls[2] = ''
        elif old_type == 'plasmid_finder':
            name_ls = old_name.rsplit('_', 2) + [old_type, '']
        elif old_type == 'Tn':
            name_ls0 = old_name.split('-', 1)
            name_ls = [name_ls0[0], '', name_ls0[1], old_type, '']
        elif old_type == 'INTEGRALL':
            name_ls0_1 = old_name.split('|', 1)
            name_ls0_2 = name_ls0_1[0].rsplit(',', 2)
            name_ls0_3 = name_ls0_2[0].split(' ', 1)
            name_ls = [f"INT_{name_ls0_3[0]}", name_ls0_1[1], name_ls0_2[2].strip('[]').split(' (')[0], old_type, getIntegrallMechanism(name_ls0_3[1])]
        elif old_type == 'ICEberg':
            name_ls0 = old_name.split('|', 5)
            if len(name_ls0) == 6:
                name_ls = [f"{name_ls0[0]}_{name_ls0[1].split('_', 1)[0]}", name_ls0[2], ' '.join(name_ls0[5].split(' ', 3)[1:3]), old_type, '']
            else:
                name_ls = [f"{name_ls0[0]}_{name_ls0[1].split('_', 1)[0]}", '', ' '.join(name_ls0[4].split(' ', 3)[1:3]), old_type, '']
        else:
            name_ls = [old_name]
    else:
        name_ls = [old_name_list[0]]
    
    if len(name_ls) < 5:
        name_ls = name_ls + ['' for i in range(5 - len(name_ls))]
    return name_ls #["genename", "genename_alias", "family_bacteria", "category", "mechanism"]

def getIntegrallMechanism(seqname: str) -> str:
    kwlist = ['integrase', 'transposase', 'recombinase', 'transposition', 'cassette']
    mechanism = ''
    for kw in kwlist:
        if kw in seqname.lower():
            mechanism = kw
            break
    return mechanism

def extractAccessionID(seqname: str, dbname: str) -> str:
    try:
        if dbname == "CARD":
            # cate_num = "ARO:" + target_id.split(':')[1][:7]
            cate_num = seqname.split('|')[4]
        elif dbname == "VFDB":
            cate_num = 'VF' + seqname.split(' (VF')[1].split(') -')[0]
    except:
        cate_num = ''
    return cate_num

def renameCardCateName(cate_name: str) -> str:
    if 'antibiotic efflux pump' in cate_name:
        sp = cate_name.split('(')[1].split(')')[0]
        cate_name = sp + ' type drug efflux'
    elif 'beta-lactamase' in cate_name:
        cate_name = 'beta-lactam'
    elif 'tetracycline' in cate_name:
        cate_name = 'Tetracycline'
    elif 'glycopeptide resistance' in cate_name:
        cate_name = 'Glycopeptide'
    elif len(cate_name) < 10:
        cate_name = 'Aminoglycoside'
    else:
        cate_name = 'Others'
    return cate_name

def createInfoDict(flist: list, outlist: list, arg_fname: str, vf_fname: str, sheet_outname: str) -> None:
    arg_sheet = pd.read_csv(arg_fname, sep='\t', index_col="ARO Accession", usecols=["ARO Accession", "CARD Short Name", "ARO Name", "AMR Gene Family", "Drug Class", "Resistance Mechanism"], dtype=str)
    vf_sheet = pd.read_csv(vf_fname, sep='\t', index_col="VFID", usecols=["VFID", "VF_Name", "VFcategory"], dtype=str)
    mark_list = ["CARD", "MGE", "VFDB"]
    
    titlelist = ["blastdbSeqID_original", "blastdbSeqLen", "genename", "genename_alias", "family_bacteria", "category", "mechanism"]
    sheet = pd.DataFrame(columns=titlelist)
    sheet.index.name = "blastdbSeqID_replaced"
    
    for nf in range(len(flist)):
        seq_dict = readFastaFile(flist[nf])
        dbmark = mark_list[nf]
        outname_fasta = outlist[nf]
        
        fasta_dict = {}
        i = 0
        for seqname0 in seq_dict:
            seqname = seqname0.replace('##', ' ')
            seq = seq_dict[seqname0]
            new_seqname = "{}_{}".format(dbmark, i)
            if dbmark == "CARD":
                accID = extractAccessionID(seqname, dbmark)
                try:
                    line_sr = arg_sheet.loc[accID]
                except:
                    name_ls = ['' for i in range(5)]
                else:
                    name_ls = [line_sr["CARD Short Name"], line_sr["ARO Name"], renameCardCateName(line_sr["AMR Gene Family"]), line_sr["Drug Class"], line_sr["Resistance Mechanism"]]
            elif dbmark == "MGE":
                name_ls = seprGeneCateName_MGE(seqname)
            elif dbmark == "VFDB":
                accID = extractAccessionID(seqname, dbmark)
                vf_gene_name0 = seqname.split(' (', 1)[1].split(') ', 1)
                vf_gene_name = vf_gene_name0[0]
                vf_mechanism = vf_gene_name0[1].split(' [')[0]
                bacteria_name = ' '.join(seqname.split(' [')[-1][:-1].split(' ')[:2])
                try:
                    line_sr = vf_sheet.loc[accID]
                except:
                    name_ls = [vf_gene_name, '', bacteria_name, '', vf_mechanism]
                else:
                    name_ls = [vf_gene_name, line_sr["VF_Name"], bacteria_name, line_sr["VFcategory"], vf_mechanism]
            i += 1
            sheet.loc[new_seqname] = [seqname, len(seq)] + name_ls
            fasta_dict[new_seqname] = seq
        writeFastaFromDict(fasta_dict, outname_fasta)
    
    sheet.to_csv(sheet_outname, sep='\t')

def mk_dir(make_path):
    if os.path.isdir(make_path) == False:
        os.mkdir(make_path)

if __name__ == "__main__":
    mk_dir(Tmp_path)
    mk_dir(Tmp_fasta_path)
    mk_dir(Tmp_M8_path)
    mk_dir(final_db_path)
    mk_dir(final_db_fasta_path)
    
    FilterFastaByLen(raw_ARG_fasta, lenfilter_ARG_fasta, lenfilter_exclude_ARGfasta, minlen=Seq_minLen, maxlen=Seq_maxLen)
    FilterFastaByLen(raw_MGE_fasta, lenfilter_MGE_fasta, lenfilter_exclude_MGE_fasta, minlen=Seq_minLen, maxlen=Seq_maxLen)
    FilterFastaByLen(raw_VF_fasta, lenfilter_VF_fasta, lenfilter_exclude_VF_fasta, minlen=Seq_minLen, maxlen=Seq_maxLen)
    
    subprocess.call("cd-hit -i {} -o {} -c {} -aS {} -n 5 -d 0 -g 1 -M 0 -T {}".format(lenfilter_ARG_fasta, cdhit_ARG_fasta, Cdhit_identity, Cdhit_identity, NUM_THREAD), shell=True)
    subprocess.call("cd-hit -i {} -o {} -c {} -aS {} -n 5 -d 0 -g 1 -M 0 -T {}".format(lenfilter_MGE_fasta, cdhit_MGE_fasta, Cdhit_identity, Cdhit_identity, NUM_THREAD), shell=True)
    subprocess.call("cd-hit -i {} -o {} -c {} -aS {} -n 5 -d 0 -g 1 -M 0 -T {}".format(lenfilter_VF_fasta, cdhit_VF_fasta, Cdhit_identity, Cdhit_identity, NUM_THREAD), shell=True)
    
    RemoveSpace(cdhit_ARG_fasta, renamed_cdhit_ARG_fasta)
    RemoveSpace(cdhit_MGE_fasta, renamed_cdhit_MGE_fasta)
    RemoveSpace(cdhit_VF_fasta, renamed_cdhit_VF_fasta)
    
    subprocess.call("makeblastdb -dbtype nucl -in {}".format(blast_db_ARG), shell=True)
    subprocess.call("makeblastdb -dbtype nucl -in {}".format(blast_db_VF), shell=True)
    
    subprocess.call("blastn -task blastn -query {} -db {} -out {} -outfmt \"6\" -evalue 0.0001 -perc_identity 80 -num_threads {}".format(blast_query_ARG, blast_db_VF, blast_output_ARG_VF, NUM_THREAD), shell=True)
    subprocess.call("blastn -task blastn -query {} -db {} -out {} -outfmt \"6\" -evalue 0.0001 -perc_identity 80 -num_threads {}".format(blast_query_MGE, blast_db_ARG, blast_output_MGE_ARG, NUM_THREAD), shell=True)
    subprocess.call("blastn -task blastn -query {} -db {} -out {} -outfmt \"6\" -evalue 0.0001 -perc_identity 80 -num_threads {}".format(blast_query_MGE, blast_db_VF, blast_output_MGE_VF, NUM_THREAD), shell=True)
    
    FilterM8(blast_output_ARG_VF, filtered_blast_output_ARG_VF, criteria=f_criteria_nucl)
    FilterM8(blast_output_MGE_ARG, filtered_blast_output_MGE_ARG, criteria=f_criteria_nucl)
    FilterM8(blast_output_MGE_VF, filtered_blast_output_MGE_VF, criteria=f_criteria_nucl)
    MaskFastaSeqByPos(blast_query_ARG, filtered_blast_output_ARG_VF, masked_ARG_fasta)
    MaskFastaSeqByPos(blast_query_MGE, filtered_blast_output_MGE_ARG, masked_MGE_fasta)
    MaskFastaSeqByPos(masked_MGE_fasta, filtered_blast_output_MGE_VF, masked_MGE_fasta)
    CutMaskedSeq(masked_ARG_fasta, corrected_ARG_fasta, minlen=Seq_minLen)
    CutMaskedSeq(masked_MGE_fasta, corrected_MGE_fasta, minlen=Seq_minLen)
    
    createInfoDict([corrected_ARG_fasta, corrected_MGE_fasta, corrected_VF_fasta], [final_ARG_fasta, final_MGE_fasta, final_VF_fasta], Category_Fname_CARD, Category_Fname_VFDB, seqname_lendict_fname)
    

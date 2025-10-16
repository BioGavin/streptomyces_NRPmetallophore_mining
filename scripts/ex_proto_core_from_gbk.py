from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import os
from Bio.SeqIO import write

def check_proto_core_num(gbk_path):
    proto_core_count = 0
    target_product = 'NRP-metallophore'
    for record in SeqIO.parse(gbk_path, 'genbank'):
        for feature in record.features:
            if feature.type == 'proto_core':
                product = feature.qualifiers.get('product', [])
                if target_product in product:
                    proto_core_count += 1
    if proto_core_count == 0:
        print(f"No proto core found in {gbk_path} with product {target_product}.")
    if proto_core_count > 1:
        print(f"Found {proto_core_count} proto cores in {gbk_path} with product {target_product}.")
    return proto_core_count

def check_proto_cluster_num(gbk_path):
    proto_cluster_count = 0
    target_product = 'NRP-metallophore'
    for record in SeqIO.parse(gbk_path, 'genbank'):
        for feature in record.features:
            if feature.type == 'protocluster':
                product = feature.qualifiers.get('product', [])
                if target_product in product:
                    proto_cluster_count += 1
    if proto_cluster_count == 0:
        print(f"No proto cluster found in {gbk_path} with product {target_product}.")
    if proto_cluster_count > 1:
        print(f"Found {proto_cluster_count} proto clusters in {gbk_path} with product NRP-metallophore.")
    return proto_cluster_count
    


def extract_proto_core_seq(gbk_path):
    proto_core_ls = []
    for record in SeqIO.parse(gbk_path, 'genbank'):
        # region_id = os.path.basename(gbk_path).split('.')[2]
        record_region_id = os.path.basename(gbk_path).rstrip('.gbk')
        for feature in record.features:
            if feature.type == 'proto_core':
                product = feature.qualifiers.get('product', [])
                if 'NRP-metallophore' in product:
                    location = feature.location
                    proto_core_seq = record.seq[location.start:location.end]
                    protocluster_number = feature.qualifiers.get('protocluster_number', [])
                    if len(protocluster_number) == 1:
                        protocluster_number = protocluster_number[0].strip()
                    else:
                        raise ValueError(f"Multiple protocluster numbers found: {protocluster_number}")
                    proto_core = SeqRecord(
                        Seq(str(proto_core_seq)),
                        id=f"{record_region_id}-protocluster_number{protocluster_number}",
                        description='Proto core sequence extracted from {}'.format(gbk_path)
                    )
                    proto_core_ls.append(proto_core)
                    
    return proto_core_ls

def ex_pep_in_target_range(feature_list, record, start, end):
    pep_records = []
    for feature in feature_list:
        if feature.type == 'CDS':
            location = feature.location
            if location.start >= start and location.end <= end:
                pep_seq = feature.qualifiers.get('translation', [''])[0]
                if pep_seq:
                    pep_records.append(pep_seq)

    if pep_records:
        concatenated_pep = '-'.join(pep_records)
        return SeqRecord(
            Seq(concatenated_pep),
            id=f"{record.id}_pep_concat_{start}_{end}",
            description=f'Concatenated peptide sequence from {record.id}: {start}-{end}'
        )
    else:
        return None

def extract_proto_core_seq_pep(gbk_path):
    proto_core_ls = []
    for record in SeqIO.parse(gbk_path, 'genbank'):
        record_region_id = os.path.basename(gbk_path).rstrip('.gbk')
        for feature in record.features:
            if feature.type == 'proto_core':
                product = feature.qualifiers.get('product', [])
                if 'NRP-metallophore' in product:
                    location = feature.location
                    proto_core = ex_pep_in_target_range(record.features, record, location.start, location.end)
                    protocluster_number = feature.qualifiers.get('protocluster_number', [])
                    if len(protocluster_number) == 1:
                        protocluster_number = protocluster_number[0].strip()
                    new_id = f"{record_region_id}-protocluster_number{protocluster_number}"
                    if proto_core:
                        proto_core.id = new_id
                        proto_core.description = f'Concatenated peptide sequence from {gbk_path}'
                    proto_core_ls.append(proto_core)
                    
    return proto_core_ls


# 示例用法
if __name__ == "__main__":
    gbk_dir = "NRP-metallophore/NRP-metallophore_BGC_GBK"
    gbk_files = [os.path.join(gbk_dir, f) for f in os.listdir(gbk_dir) if f.endswith('.gbk')]

    all_proto_core_count = 0
    all_proto_cluster_count = 0
    proto_core_ls = []
    proto_core_pep_ls = []

    for gbk_path in gbk_files:
        proto_core_count = check_proto_core_num(gbk_path)
        all_proto_core_count += proto_core_count
        proto_cluster_count = check_proto_cluster_num(gbk_path)
        all_proto_cluster_count += proto_cluster_count

        proto_core = extract_proto_core_seq(gbk_path)
        proto_core_ls += proto_core

        proto_core_pep = extract_proto_core_seq_pep(gbk_path)
        proto_core_pep_ls += proto_core_pep
        
    print(f"Total proto cores found: {all_proto_core_count}")
    print(f"Total proto clusters found: {all_proto_cluster_count}")

    with open("NRP-metallophore/NPR-metallophore_polymers_Tree/proto_core_sequences.fasta", "w") as fasta_out:
        write(proto_core_ls, fasta_out, "fasta")
    
    with open("NRP-metallophore/NPR-metallophore_polymers_Tree/proto_core_pep_sequences.fasta", "w") as fasta_out_pep:
        write(proto_core_pep_ls, fasta_out_pep, "fasta")



    
    

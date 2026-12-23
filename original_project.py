#################################################################
#           "Basic Phylogenic Mapper for Influenza"             #
#      Written by: Morrigan Mahady, MPH Student @ UTHealth      #
#            Final Project for PHW2780 Section 700              #
#                       April 17, 2023                          #
#################################################################

# ORIGINAL COURSE PROJECT FILE -- WILL ARCHIVE AT SOME POINT, BUT KEPT FOR REFERENCE NOW

# Requires Python 3.9 or less
# Environment stored as TXT files in the main project directory

# Imports
import csv, json, os, sys, argparse
from io import StringIO
import pymuscle5
from Bio import Entrez, SeqIO, AlignIO, Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from ete3 import PhyloTree, TreeStyle, TextFace, NodeStyle, AttrFace, NCBITaxa, TreeFace, TreeNode

# Functions

def main():
    # Determines if variables were passed in command line. If not, prompts on console
    args = sys.argv
    if len(args)>2:
        packaged_infiles,types,outfile,title,email = arg_parse(args[1:])
    else:
        packaged_infiles,types,outfile,title,email = prompt_parse()

    Entrez.email = email

    # Generates Aggregate Tree from prompt data
    print("Processing to create tree")
    tree, ts = aggregate_tree(packaged_infiles,types,title)
    print("Rendering tree")
    tree.render(outfile,tree_style=ts)
    print(f"Processing Complete! Check out your completed tree at {outfile}")

def arg_parse(argv):
    """
    Gets variables from the command line
    Dependences: sys, argparse, os

    Parameters
    ----------
    argv : List
        List of arguments passed on the command line

    Returns
    -------
    packaged_infiles : List
        List of [PATH, STRUCTURE] for each desired file
    packaged_types : List
        List of data types, only nucleotide and protein supported
    outfile : Path
        Path to save the rendered tree, PDF or PNG
    title : String
        Title for Project
    email : String
        Email for the Entrez System
    """
    
    argParser = argparse.ArgumentParser(prog="Basic Phylogenic Mapper",
                                        description="For PHWM #### Final Project",
                                        epilog="Morrigan Mahady, April 2023")
    argParser.add_argument("-i", "--infile", action="append", help="Input CSV file path, must be formatted properly", required=True)
    argParser.add_argument("-o","--outfile", help="File path to save produced tree diagram, must be PDF or PNG", required=True)
    argParser.add_argument("-subj","--subject", help="Subject Studied, String", required=True)
    argParser.add_argument("-p","--protein",action="store_const",default=False,const=True,help="Adds processing for proteins")
    argParser.add_argument("-nt","--nucleotide",action="store_const",default=False,const=True,help="Adds processing for nucleotides")
    argParser.add_argument("-struct","--structure", action="append",help="Structure Studied, in same order as infiles", required=True)
    argParser.add_argument("-entrez","--entrez",help="Email for Entrez system",required=True)

    args = argParser.parse_args(argv)
 
    csv_extensions=[".csv"]
    output_extensions=[".pdf",".png"]
 
    if not args.infile:
        sys.exit("Must pass an infile")
    if args.infile:
        for path in args.infile:
            if not os.path.isfile(path):
                sys.exit(f"{path} could not be found, check your path")
            if os.path.splitext(path)[1].lower() not in csv_extensions:
                sys.exit(f"{path} is invalid. Please have a CSV file. Accepted extensions are {', '.join([ext for ext in csv_extensions])}")
    if args.outfile:
            path = args.outfile
            if not os.path.isdir(os.path.dirname(path)):
                sys.exit(f"{os.path.dirname(path)} could not be found, check your path")
            if os.path.splitext(path)[1].lower() not in output_extensions:
                sys.exit(f"{path} is invalid. Accepted extensions are {', '.join([ext for ext in output_extensions])}")        
    if len(args.infile) != len(args.structure):
        sys.exit("Must define a structure for each infile!")
    
    title = args.subject
    
    packaged_infiles = []
    for i in range(len(args.infile)):
        packaged_infiles.append([args.infile[i],args.structure[i]])
    
    packaged_types = []
    if args.protein:
        packaged_types.append("protein")
    if args.nucleotide:
        packaged_types.append("nucleotide")
        
    if args.outfile:
        outfile = args.outfile
    else:
        outfile = False
    
    email = args.entrez.strip().lower()

    return(packaged_infiles,packaged_types,outfile,title,email)

def prompt_parse():
    """
    Gets variables from the console prompts.
    Dependencies: os

    Returns
    -------
    packaged_infiles : List
        List of [PATH, STRUCTURE] for each desired file
    packaged_types : List
        List of data types, only nucleotide and protein supported
    outfile : Path
        Path to save the rendered tree, PDF or PNG
    title : String
        Title for Project
    entrez_email : String
        Email for the Entrez system
    """
    q = False
    q2 = False
    entrez_email = ""
    outfile = False
    title = ""
    types = []
    packaged_infiles = []
    csv_extensions=[".csv"]
    output_extensions=[".pdf",".png"]

    while not q:
        while not entrez_email:
            entrez_email = input("Enter an email address for the Entrez system, as it is required: ").strip().lower()
            if entrez_email.lower() == "q":
                entrez_email = ""
                q=True
                break
        while not title:
            title = input("Subject Studied (Title): ").strip()
            if title.lower() == "q":
                title = ""
                q=True
                break
            elif title:
                case_change = input("Would you like to convert to Title Case? [Y/N] ").strip().upper()
                if case_change == "Y":
                    title = title.title()
        while not q2:
            path = input ("Please input a properly formatted CSV file path for processing: ").strip()
            if not os.path.isfile(path):
                print(f"{path} could not be found, check your path")
                path = ""
            elif os.path.splitext(path)[1].lower() not in csv_extensions:
                print(f"{path} is invalid. Please have a CSV file. Accepted extensions are {[ext for ext in csv_extensions].join(', ')}")
                path = ""
            if path:
                if path.lower() == "q":
                    path = ""
                    q = True
                    break
                struct = input("What structure is in this file? ").strip().lower()
                if struct == "Q":
                    struct = ""
                    q = True
                    break
                elif struct:
                    packaged_infiles.append([path,struct])
            done = input("Would you like to add more files? [Y/N] ").strip().upper()
            if done == "Y":
                q2 = False
            elif done == "q":
                q2 = True
                q = True
                break
            elif done == "N":
                q2 = True
        while not types:
            prot = input("Do all files contain NCBI codes for Proteins? [Y/N] ").strip().upper()
            if prot == "Y":
                types.append("protein")
            elif prot == "Q":
                types = []
                q = True
                break
            nuc = input("Does all files contain NCBI codes for Nucleotides? [Y/N] ").strip().upper()
            if nuc == "Y":
                types.append("nucleotide")
            elif nuc == "Q":
                types = []
                q = True
                break
            if not types:
                print("We can only process nucleotides and proteins at this time.")
        while not outfile:
            path = input("Enter a file where the final tree can be saved. Only PDF or PNG accepted: ").strip()
            if path.lower() == "q":
                q = True
                break
            if not os.path.isdir(os.path.dirname(path)):
                print(f"{os.path.dirname(path)} could not be found, check your path")
                path = ""
            elif os.path.splitext(path)[1].lower() not in output_extensions:
                print(f"{path} is invalid. Please have a CSV file. Accepted extensions are {[ext for ext in output_extensions].join(', ')}")
                path = ""
            else:
                outfile = path
                return (packaged_infiles,types,outfile,title,entrez_email)

def process_csv(inpath,encoding="utf-8-sig",save=False):
    """
    Reads the strain information from an organized CSV file and converts it into a dictionary.
    
    Dependencies: csv, json, os

    Parameters
    ----------

    csv_path : Path
        Path to CSV file containing strain information
    
    encoding: String, Optional
        String of the encoding format of the target CSV file.
        Default is "utf-8-sig"
    
    save: Path, Optional
        Path of the location to save the data as a JSON format TXT file
        Default is False

    Returns
    -------
    targets : Dictionary
        Dictionary that contains the information from the csv file:
            - "keys" contains the header row, in list format
            - "targets" contains a list of dictionaries
                - Each dictionary corresponds to a "row" in the csv file
                - The "keys" are the keys to the information
            - Also saved as a JSON format .TXT file in utf-8 encoding
    """

    with open(inpath,"r",encoding=encoding) as file:
        reader = csv.reader(file)
        i = 0
        targets = {"targets": []}
        for row in reader:
            if i == 0:
                headers = row
                targets["keys"] = headers
            else:
                building_dict = {}
                for j in range(len(headers)):
                    item = headers[j]
                    building_dict[item] = row[j]
                targets["targets"].append(building_dict)
            i += 1

    if save:
        save_path = save+"\\"+os.path.splitext(os.path.basename(inpath))[0]+"_dictionary.txt"
        json.dump(targets,open(save_path,"w"))

    return targets

def get_NCBI_fasta(acc_info,db,taxa=False,save_path=False,prefix=""):
    """
    Interacts with NCBI GenBank's Entrez system to retrieve nucleotide data in FASTA format.
    Option to replace FASTA header with NCBI Taxonomy ID.
    Saves data to specified file in write mode if desired.
    
    Dependences: BioPython (Entrez), IO (StringIO)

    Parameters
    ----------
    nuc_info : List or Dictionary
        List - if taxa = False, a list of NCBI nucleotide accession numbers
        Dictionary - if taxa = True, a dictionary where NCBI nucleotide accession numbers are keys
            and values are the NCBI taxonomy IDs.

    taxa : Boolean
        If True, will attempt to replace the FASTA file header contents with the NCBI Taxonomy ID.
        Default is False
    
    save_path: Path, Optional
        Path where the NCBI data should be saved in FASTA format
        Default is False

    prefix : String, Optional
        Prefix for saved file
        Default is an empty string
    
    Returns
    -------
    outfile : String
        String of the contents of the file-like object that contained the FASTA sequences.
        Optionally saved to disc based on save_path.
    """
    # Validating taxa=False if nuc_info is not a dictionary
    if taxa:
        try:
            if not isinstance(acc_info,dict):
                taxa = False
                raise TypeError("No dictionary provided to substitute, changing taxa to FALSE")
        except Exception as e:
            print(e)

    # Extracting list of accession numbers
    if isinstance(acc_info,dict):
        ncbi_ids = acc_info.keys()
    else:
        ncbi_ids = acc_info

    # Ensuring there's at least one accession number
    if len(ncbi_ids) < 1:
        raise ValueError("Unable to use Empty Object")

    if not taxa:
    # If NOT swapping taxa IDs
        outfile = StringIO()
        for acc_num in ncbi_ids:
            with Entrez.efetch(db=db, id=acc_num, rettype="fasta",retmode="text") as handle:
                for line in handle:
                    outfile.write(line.strip()+"\n")
    if taxa:
        outfile = StringIO()
        for acc_num in ncbi_ids:
            with Entrez.efetch(db=db, id=acc_num, rettype="fasta",retmode="text") as handle:
                i = 0
                for line in handle:
                    if i == 0:
                        outfile.write(f">{acc_info[acc_num]}\n")
                    else:
                        outfile.write(line.strip()+"\n")
                    i += 1

    if save_path:
        path = f"{save_path}\\{prefix}_nucleotide_ncbi_fasta.fasta"
        with open(path,"w") as savefile:
            savefile.write(outfile.getvalue())

    return outfile.getvalue()

def perform_alignment(sequence_file,save_path=False):
    """
    Performs a single multiple sequence alignment using the PPP algorithm of MUSCLE5.
    Takes a file or file-like object that contains sequences in FASTA format, and returns a file-like object containing the sequence alignment.
    Optionally saves the alignment to a file.
    
    Dependences: BioPython (SeqIO, AlignIO, Align.MultipleSeqAlignment, Seq.Seq, SeqRecord.SeqRecord), pymuscle5, IO (StringIO)

    Parameters
    ----------
    sequence_file : Path or File-Like Object
        File path or File-Like Object containing sequences in FASTA format

    save_path : Path, Optional
        Path to save the Multiple Sequence Alignment in FASTA Format.
        Default is False.

    Returns
    -------
    msa_handle : String
        String of the contents of the file-like object containing the Multiple Sequence Alignment.
        Optionally saved to disc based on save_path.
    """

    aligner = pymuscle5.Aligner()
    fasta_sequences = SeqIO.parse(sequence_file,"fasta")
    msa = MultipleSeqAlignment([])
    
    records = [pymuscle5.Sequence(record.id.encode(), bytes(record.seq)) for record in fasta_sequences]

    muscled = aligner.align(records)

    for sequence in muscled.sequences:
        msa.append(SeqRecord(Seq(sequence.sequence.decode()),id=sequence.name.decode()))

    for sequence in msa:
        sequence.description = ""

    msa_handle = StringIO()
    AlignIO.write(msa,msa_handle,"fasta")

    if save_path:
        outpath = save_path+"_msa.fasta"
        with open(outpath,"w") as outfile:
            outfile.write(msa_handle.getvalue())
    
    return msa_handle.getvalue()

def get_tree(alignment_file,method="nj",save_path=False):
    """
    Calcalates a distance matrix from a Multiple Sequence Alignment, and calculates a Phylogenic Tree.
    Tree Calculation with Neighbor Joining ("nj") or Unweighted Pair Group Method with Arithmetic Mean ("upgma") methods.

    Dependences: BioPython (AlignIO, Phylo, Phylo.TreeConstruction), IO (StringIO)

    Parameters
    ----------
    alignment_file : Path or File-Like Object
        File path or File-Like Object containing Multiple Sequence Alignment in FASTA format

    method : String, Optional
        String indicating which method should be used to calculate the Phylogenic Tree from the Distance Matrix.
        "nj" : Neighbor Joining (Default)
        "upgma" : Unweighted Pair Group Method with Arithmetic Mean

    save_path : Path, Optional
        Path to save the produced Phylogenic Tree in Newick Format
        Default is False.

    Returns
    -------
    tree_handle : String
        String of the contents of the file-like object containing the Phylogenic Tree in Newick format
        Optionally saved to disc based on save_path.
    """

    calculator = DistanceCalculator("identity")
    constructor = DistanceTreeConstructor()

    alignment = AlignIO.read(alignment_file,"fasta")
    distance = calculator.get_distance(alignment)

    if method == "nj":
        constructed_tree = constructor.nj(distance)
    elif method == "upgma":
        constructed_tree = constructor.upgma(distance)
    elif method != "nj" and format != "upgma":
        raise ValueError("BioPython's Tree Constructor only supports NJ and UPGMA methods at this time")

    tree_handle = StringIO()
    Phylo.write(constructed_tree,tree_handle,"newick")

    if save_path:
        outpath = f"{save_path}_{format}tree_.tree"
        with open(outpath,"w") as outfile:
            outfile.write(tree_handle.getvalue())
        
    return tree_handle.getvalue()

def style_tree(tree_file, msa_file, title, acc_to_taxvac, save_path = False):
    """
    Imports the phylogenic tree, annotates nodes, and applies styles to make Vaccine Components distinct.

    Dependences: ETE3 (PhyloTree, NCBITaxa, NodeStyle, TreeStyle, AttrFace, TextFace)

    Parameters
    ----------
    tree_file : Path or File-Like Object
        File path or File-Like Object containing Phylogenic Tree in Newick format

    msa_file : Path or File-Like Object
        File path or File-Like Object containing Multiple Sequence Alignment used to create Phylogenic Tree

    title : String
        Desired Title for the Tree

    acc_to_taxvac: Dictionary
        Dictionary where Accession Numbers are keys, with a list of [Taxonomy ID, Vaccination Component] as values

    save_path : Path, Optional
        Path to save the rendered Phylogenic Tree in PDF or PNG format
        Default is False.

    Returns
    -------
    phylo_tree : ETE3 Tree Object
        Phylogenic Tree with Nodes Styled

    ts : ETE3 TreeStyle Object
        Tree Style to apply to the Phylogenic Tree in rendering
    """
    
    # Ensures that the NCBI Taxa Library is accessed
    ncbi = NCBITaxa()

    phylo_tree = PhyloTree(tree_file,format=3,alignment=msa_file,alg_format="fasta")

    style_main = NodeStyle()
    style_main["hz_line_type"], style_main["vt_line_type"] = 0,0
    style_main["hz_line_color"], style_main["fgcolor"] = "#FF0000", "#FF0000"
    style_main["bgcolor"] = "#FFFFFF"

    style_vacc = NodeStyle()
    style_vacc["hz_line_color"], style_vacc["fgcolor"] = "#16139A", "#16139A"
    style_vacc["bgcolor"] = "#B2EDFA"

    for node in phylo_tree.get_leaves():
        node.set_style(style_main)
        node.add_features(taxa=acc_to_taxvac[node.name][0],vaccine=acc_to_taxvac[node.name][1])
        node.annotate_ncbi_taxa(taxid_attr="taxa")
        node.add_face(AttrFace('sci_name',fstyle="italic"), column=0, position="branch-bottom")
        #node.add_face(SequenceFace(node.sequence,seqtype="nt"),column=0,position="aligned")
        if node.vaccine == "TRUE":
            node.set_style(style_vacc)
            node.add_face(TextFace("Vaccine Component",fstyle="italic",fsize=8),column=0,position="branch-bottom")

    ts = TreeStyle()
    ts.show_leaf_name = False
    ts.show_branch_length = True
    ts.show_scale = True
    ts.show_branch_support = False
    ts.draw_aligned_faces_as_table = True
    ts.extra_branch_line_color = "lightgray"
    ts.title.add_face(TextFace(title,fsize=20),column=0)
    ts.scale = 1200

    if save_path:
        phylo_tree.render(save_path,tree_style=ts)

    
    return phylo_tree, ts

def process_ncbi_to_tree(csv_infile,structure,type,save_path=False):
    """
    Full processing from CSV File to Phylogenic Tree with Styling.
    Option to save to disc

    Dependences: csv, json, os, BioPython (Entrez, SeqIO, AlignIO, Align.MultipleSeqAlignment, Seq.Seq, SeqRecord.SeqRecord), IO (StringIO), ETE3 (PhyloTree, NCBITaxa, NodeStyle, TreeStyle, AttrFace, TextFace)

    Parameters
    ----------
    csv_infile : Path or File-Like Object
        Path to CSV file containing strain information

    structure : String
        String describing the structure the file describes

    type : String
        Nucleotide or Protein, to select the proper database

    save_path : Path, Optional
        Path to save rendered and styled tree.
        Default is False

    Returns
    -------
    styled_tree : Tuple (phylo_tree, ts)
        phylo_tree : ETE3 Tree Object
            Phylogenic Tree with Nodes Styled

        ts : ETE3 TreeStyle Object
            Tree Style to apply to the Phylogenic Tree in rendering 
    """

    # Process CSV
    csv_info = process_csv(csv_infile,encoding="utf-8-sig")

    # Make processing dictionaries
    taxonomy_key = csv_info["keys"][1]
    nucleotide_key = csv_info["keys"][2]
    protein_key = csv_info["keys"][3]
    vaccine_status_key = csv_info["keys"][4]

    type=type.lower().strip()

    if type == "protein":
        db = "protein"
        type_key = protein_key
    elif type == "nucleotide":
        db = "nuccore"
        type_key = nucleotide_key

    # Make processing dictionaries
    acc_to_taxvac = {}
    for target in csv_info["targets"]:
        acc_to_taxvac[target[type_key]]=[target[taxonomy_key], target[vaccine_status_key].upper()]

    
    # Get FASTA Sequences
    sequences = get_NCBI_fasta(acc_to_taxvac,db,taxa=False)

    # Multiple Sequence Alignment
    msa = perform_alignment(StringIO(sequences))

    # Distance Matrix and Tree Calculation
    tree = get_tree(StringIO(msa),method="nj")

    # Style Tree
    title = f"{structure.title()} {type.title()}"
    styled_tree = style_tree(tree,msa,title,acc_to_taxvac)

    if save_path:
        styled_tree[0].render(save_path,tree_style=styled_tree[1])

    return styled_tree

def aggregate_tree(csv_infiles,acc_types,subject,save_path=False):
    """
    Generates a Grouped Tree from multiple infiles. 
    Dependences: csv, json, os, BioPython (Entrez, SeqIO, AlignIO, Align.MultipleSeqAlignment, Seq.Seq, SeqRecord.SeqRecord), IO (StringIO), ETE3 (PhyloTree, NCBITaxa, NodeStyle, TreeStyle, AttrFace, TextFace)

    Parameters
    ----------
    csv_infiles : List of Lists
        List of [Infile_Path, Structure] for all files to process
    
    acc_types : List
        List of accession number types. Only Protein and Nucleotide currently supported

    subject : String
        Subject studied to create title for Aggregate Tree

    save_path : Path, Optional
        Path to save rendered and styled tree.
        Default is False

    Returns
    -------
    agg_tree : ETE3 Tree Object
        Phylogenic Tree with nodes that contain sub-trees

    ts : ETE3 TreeStyle Object
        Tree Style to apply to the Aggregate Phylogenic Tree in rendering 
    """

    agg_tree = TreeNode(dist = 0.01)

    for infile in csv_infiles:
        path,struct = infile[0], infile[1].title()
        struct_node = TreeNode(name=struct.title())
        for acc_type in acc_types:
            type_node = TreeNode(name=acc_type.title())
            mini_tree,mini_ts = process_ncbi_to_tree(path,struct,acc_type)
            T = TreeFace(mini_tree,mini_ts)
            type_node.add_face(T,column=0,position="aligned")
            struct_node.add_child(child=type_node,dist=0.2)
        agg_tree.get_tree_root().add_child(child=struct_node,dist=0.2)
        
    title = f"{subject}"

    ts = TreeStyle()
    ts.show_leaf_name = False
    ts.show_branch_support = False
    ts.draw_aligned_faces_as_table = True
    ts.extra_branch_line_color = "lightgray"
    ts.title.add_face(TextFace(title,fsize=30),column=0)
    ts.aligned_header.add_face(TextFace("  ",fsize=20),column=0)
    ts.scale = 1200
    if save_path:
        agg_tree.render(save_path,tree_style=ts)
    return agg_tree, ts

if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print('Interrupted')
        try:
            sys.exit(130)
        except SystemExit:
            os._exit(130)
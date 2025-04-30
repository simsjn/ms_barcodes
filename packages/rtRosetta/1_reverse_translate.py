import os,sys
import argparse
import hashlib
from collections import namedtuple
from string import Template

script_path = os.path.realpath(__file__)
ms_barcoding_dir = '/'.join(script_path.split('/')[:-3])


job_template = Template('''solutions 1
repeat 8
LOGFILE "${fname}"
pattern
  BamHI GGATCC
  NdeI CATATG
  XhoI CTCGAG
  NheI GCTAGC
  BsaI GGTCTC
  BsaI GAGACC
  BsmBI CGTCTC
  BsmBI GAGACG
  PolyA AAAAAAAA
  PolyG GGGGG
  PolyT TTTTTTTT
  PolyC CCCCCCCC
  Aarl  CACCTGC
  EcoRI GAATTC
//
                      
codon ${codon}

protein
${sequence}
//'''
)

organism_names = {'yeast' : 'S. cerevesiae', 'ecoli': 'E. coli', 'human': 'H. sapiens'}


def parse_arguments( argv ):
    argv_tmp = sys.argv
    sys.argv = argv
    description = 'Reverse Translate accepts a protein sequences and uses DNAWorks to generate a DNA sequence representing the most likely non-degenerate coding sequence.'
    parser = argparse.ArgumentParser( description = description )
    parser.add_argument('-seqs', type=str, nargs='*', help='one or more sequences')
    parser.add_argument('-seq_list', type=str, help='a list file of all sequences')
    parser.add_argument('-organism', type=str, default='yeast', choices=['yeast', 'ecoli', 'human'], help="yeast display or ecoli expression")
    parser.add_argument('-queue', type=str, default='cpu', help="multiprocess")
    parser.add_argument('-cpus_per_node', type=int, default=10, help="multiprocess")
    parser.add_argument('-padding', type=int, default=-1, help='pad all the sequences to the same length')
    parser.add_argument('-padding_seq', type=str, default='GGS', help='linker sequence to add')
    parser.add_argument('-num_of_jobs', type=int, default=20, help="multiprocess")
    parser.add_argument('-rename_fname', type=str, default="rename.list", help="the name of the output file")
    parser.add_argument('-submition_fname', type=str, default="submition_commands.list", help="the name of the output file")
    args = parser.parse_args()
    sys.argv = argv_tmp
    return args

def get_key( md5_str, existing_keys, key_len = 25):
    index = 0
    while True:
        key = md5_str[ index : index+key_len ]
        if key not in existing_keys:
            break
        else:
            index += 1
            if index >= 8:
                print( "Key conflict, you are so lucky. There must be lots of duplicates" )
                exit(0)

    return key

def div_commands( ls, n ):
    assert( n>0 )
    ls_len = len(ls)
    if n >= ls_len:
        return [ [ii] for ii in ls ]
    else:
        j = ls_len / n
        k = ls_len % n
        ls_return = []
        for i in xrange(0,(n-1)*j,j):
            ls_return.append(ls[i:i+j])
        ls_return.append(ls[(n-1)*j:])
        return ls_return

def main( argv ):
    args = parse_arguments( argv )
    SeqInfo = namedtuple('SeqInfo', 'key name sequence')
    seqs_dict = { } # use a dict to store all sequences
    md5 = hashlib.md5()
    commands_all = list()
    if args.seqs == None:
        assert (args.seq_list != None)
        with open(args.seq_list) as f:
            all_seqs = [line.strip() for line in f]
        for seq in all_seqs:
            temp = seq.split()
            prot_name = temp[0]
            prot_seq = temp[1]
            if args.padding != -1:
                prot_seq = (prot_seq+args.padding_seq*100)[:args.padding]
            # currently the first is name and the second is the sequence
            md5.update(prot_name)
            key = get_key( md5.hexdigest(), seqs_dict.keys() )
            seqs_dict[key] = SeqInfo(key=key, name = prot_name, sequence = prot_seq)
    else:
        all_seqs = args.seqs
        for seq in all_seqs:
            prot_seq = seq
            if args.padding != -1:
                prot_seq = (prot_seq+args.padding*100)[:args.padding]
            md5.update(prot_seq)
            key = get_key( md5.hexdigest(), seqs_dict.keys() )
            seqs_dict[key] = SeqInfo(key=key, name=seq, sequence=prot_seq)

    for key, val in seqs_dict.items():
        job_fname = val.key + '.dwj'
        output_fname = val.key + '.dwo'
        job_str = job_template.substitute(
            fname=output_fname, sequence=val.sequence, codon=organism_names[args.organism])
        with open(job_fname, 'w') as f:
            f.write( job_str )
        commands_all.append( 'apptainer exec %s/apptainers/ms_barcoding.sif DNAWorks %s' % (ms_barcoding_dir, job_fname) )
        #commands_all.append( '/net/software/DNAWorks/dnaworks %s' % job_fname )

    with open('dnaworks_commands_all.list', 'w') as f:
        for com in commands_all:
            f.write(com + '\n')
    commands_divided = div_commands( commands_all, args.num_of_jobs )

    job_submition_commands = []
    for index, coms in enumerate( commands_divided ):
        with open('dnaworks_commands_%d.list' % index, 'w') as f:
            for com in coms:
                f.write( com + '\n' )
        job_submition_commands.append( "sbatch -p %s -N 1 -n %d -o /dev/null -e /dev/null --mem=10g --wrap=\"cat dnaworks_commands_%d.list | parallel\"" % (args.queue, args.cpus_per_node, index) )
    with open( args.submition_fname, 'w') as f:
        for com in job_submition_commands:
            f.write(com+'\n')
    with open( args.rename_fname, 'w') as f:
        for key, val in seqs_dict.items():
            f.write( "%s %s %s\n" % (val.key, val.name, val.sequence) )


    # print( "Job file generation done!!! Now submit all the DNAworks job to digs." )
    # print( "Run the command below:\n")
    # print( "cat submition_commands.list | bash")
    # print( "\nGood luck!!!\n")

if __name__ == '__main__':
        main( sys.argv )

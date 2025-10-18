import pytest
from assignment0_template import protein_counter, kmer_counter, print_function, main
import os
from unittest import TestCase

# Sample data for testing
fasta_content1 = """>4MGY_1|Chain A[auth E]|Rap guanine nucleotide exchange factor 4|Mus musculus (10090)
GSPESFPDAHMRMILRKPPGQRTVDDLEIIYDELLHIKALSHLSTTVKRELAGVLIFESHAKGGTVLFNQGEEGTSWYIILKGSVNVVIYGKGVVCTLHEGDDFGQLALVNDAPRAASIVLREDNCHFLRVDKEDFNRILRDVEANTVRLKEHDQDVLVLEKVPAGNRAANQGNSQPQQKYTVMSGTPEKILEHFLETIRLEPSLNEATDSVLNDFVMMHCVFMPNTQLCPALVAHYHAQPSQGTEQERMDYALNNKRRVIRLVLQWAAMYGDLLQEDDVAMAFLEEFYVSVSDDARMMAAFKEQLPELEKIVKQISEDAKAPQKKHKVLLQQFNTGDERAQKRQPIRGSDEVLFKVYCIDHTYTTIRVPVAASVKEVISAVADKLGSGEGLIIVKMNSGGEKVVLKSNDVSVFTTLTINGRLFACPREQFDSLTPLPEQEGPTTGTVGTFELMSSKDLAYQMTTYDWELFNCVHELELIYHTFGRHNFKKTTANLDLFLRRFNEIQFWVVTEVCLCSQLSKRVQLLKKFIKIAAHCKEYKNLNSFFAIVMGLSNVAVSRLALTWEKLPSKFKKFYAEFESLMDPSRNHRAYRLTAAKLEPPLIPFMPLLIKDMTFTHEGNKTFIDNLVNFEKMRMIANTARTVRYYRSQPFNPDAAQANKNHQDVRSYVRQLNVIDNQRTLSQMSHRLEPRRP
>4MAY_1|Chain A[auth E]|Rap guanine nucleotide exchange factor 4|Mus musculus (10090)
GSPESFPDAHMRMILRKPPGQRTVDDLEIIYDELLHIKALSHLSTTVKRELAGVLIFESHAKGGTVLFNQGEEGTSWYIILKGSVNVVIYGKGVVCTLHEGDDFGQLALVNDAPRAASIVLREDNCHFLRVDKEDFNRILRDVEANTVRLKEHDQDVLVLEKVPAGNRAANQGNSQPQQKYTVMSGTPEKILEHFLETIRLEPSLNEATDSVLNDFVMMHCVFMPNTQLCPALVAHYHAQPSQGTEQERMDYALNNKRRVIRLVLQWAAMYGDLLQEDDVAMAFLEEFYVSVSDDARMMAAFKEQLPELEKIVKQISEDAKAPQKKHKVLLQQFNTGDERAQKRQPIRGSDEVLFKVYCIDHTYTTIRVPVAASVKEVISAVADKLGSGEGLIIVKMNSGGEKVVLKSNDVSVFTTLTINGRLFACPREQFDSLTPLPEQEGPTTGTVGTFELMSSKDLAYQMTTYDWELFNCVHEAAVVTWATWAATTANLDLFLRRFNEIQFWVVTEVCLCSQLSKRVQLLKKFIKIAAHCKEYKNLNSFFAIVMGLSNVAVSRLALTWEKLPSKFKKFYAEFESLMDPSRNHRAYRLTAAKLEPPLIPFMPLLIKDMTFTHEGNKTFIDNLVNFEKMRMIANTARTVRYYRSQPFNPDAAQANKNHQDVRSYVRQLNVIDNQRTLSQMSHRLEPRRP
"""
fasta_content2 = """>1FCS_1|Chain A|MYOGLOBIN|Physeter catodon (9755)
MVLSEGEWQLVLHVWAKVEADVAGHGQDILIRLFKSHPETLEKFDRFKHLKTEAEMKASEDLKKVGVRVLTALGAILKKKGHHEAELKPLAQSHATKHKIPIKYLEFISEAIIHVLHSRHPGNFGADAQGAMNKALELFRKDIAAKYKELGYQG
"""
fasta_content3 = """>5GHY_1|Chains A, B|Beta-lactamase|Bacillus licheniformis (1402)
GPMKTEMKDDFAKLEEQFDAKLGIFALDTGTNRTVAYRPDERFAFASTIKALTVGVLLQQKSIEDLNQRITYTRDDLVNYNPITEKHVDTGMTLKELADASLRYSDNAAQNLILKQIGGPESLKKELRKIGDEVTNPERFHPELNEVNPGETQDTSTARALVTSLRAFALEDKLPSEKRELLIDWMKRNTTGDALIRAGVPDGWEVADKTGAASYGTRNDIAIIWPPKGDPVVLAVLSSRDKKDAKYDDKLIAEATKVVMKALNMNGK
"""

@pytest.fixture
def create_fasta_files(tmp_path):

    fasta_file1 = tmp_path / "test_fasta1.fasta"
    fasta_file2 = tmp_path / "test_fasta2.fasta"
    fasta_file3 = tmp_path / "test_fasta3.fasta"
    
    fasta_file1.write_text(fasta_content1)
    fasta_file2.write_text(fasta_content2)
    fasta_file3.write_text(fasta_content3)
    
    return fasta_file1, fasta_file2, fasta_file3

def test_protein_counter(create_fasta_files):
    fasta_file1, fasta_file2, fasta_file3 = create_fasta_files
    
    assert protein_counter(str(fasta_file1)) == 2
    assert protein_counter(str(fasta_file2)) == 1
    assert protein_counter(str(fasta_file3)) == 1

def test_kmer_counter(create_fasta_files):
    fasta_file1, fasta_file2, fasta_file3 = create_fasta_files
    
    expected_kmer_counts1 = {'VL': 20, 'LE': 19, 'AA': 18, 'TV': 14, 'RL': 14, 'EL': 12, 'TT': 12, 'GT': 12, 'FN': 12, 'QL': 12, 'EK': 12, 'DA': 10, 'LR': 10, 'LL': 10, 'AL': 10, 'LS': 10, 'LF': 10, 'EG': 10, 'SV': 10, 'LV': 10, 'KE': 10, 'DV': 10, 'AN': 10, 'SQ': 10, 'LN': 10, 'VA': 10, 'LI': 9, 'VV': 9, 'GS': 8, 'PE': 8, 'RM': 8, 'IL': 8, 'DD': 8, 'DL': 8, 'VK': 8, 'KR': 8, 'LA': 8, 'FE': 8, 'LK': 8, 'VI': 8, 'RA': 8, 'IV': 8, 'ED': 8, 'FL': 8, 'RV': 8, 'NT': 8, 'VR': 8, 'KV': 8, 'QP': 8, 'IR': 8, 'PS': 8, 'EQ': 8, 'VS': 8, 'LT': 8, 'FK': 7, 'KK': 7, 'TF': 7, 'ES': 6, 'AH': 6, 'RT': 6, 'II': 6, 'DE': 6, 'IK': 6, 'SH': 6, 'RE': 6, 'AK': 6, 'KG': 6, 'NQ': 6, 'QG': 6, 'GE': 6, 'VN': 6, 'NV': 6, 'TL': 6, 'HE': 6, 'GD': 6, 'DF': 6, 'ND': 6, 'PR': 6, 'DN': 6, 'GN': 6, 'NS': 6, 'QK': 6, 'VM': 6, 'MS': 6, 'SG': 6, 'KI': 6, 'TI': 6, 'EP': 6, 'SL': 6, 'AQ': 6, 'QE': 6, 'NK': 6, 'RR': 6, 'LQ': 6, 'LP': 6, 'QF': 6, 'EV': 6, 'ID': 6, 'KL': 6, 'PL': 6, 'SK': 6, 'TA': 6, 'NL': 6, 'KF': 6, 'IY': 5, 'EA': 5, 'AV': 5, 'SF': 4, 'PD': 4, 'MR': 4, 'MI': 4, 'PP': 4, 'GQ': 4, 'QR': 4, 'VD': 4, 'EI': 4, 'YD': 4, 'LH': 4, 'KA': 4, 'AG': 4, 'GV': 4, 'HA': 4, 'GG': 4, 'EE': 4, 'YG': 4, 'VC': 4, 'AP': 4, 'AS': 4, 'NC': 4, 'HF': 4, 'DK': 4, 'NR': 4, 'EH': 4, 'QD': 4, 'VP': 4, 'PA': 4, 'PQ': 4, 'QQ': 4, 'YT': 4, 'TP': 4, 'NE': 4, 'AT': 4, 'DS': 4, 'MM': 4, 'HC': 4, 'CV': 4, 'VF': 4, 'FM': 4, 'MP': 4, 'LC': 4, 'CP': 4, 'TE': 4, 'ER': 4, 'MD': 4, 'YA': 4, 'WA': 4, 'AM': 4, 'MA': 4, 'AF': 4, 'EF': 4, 'FY': 4, 'YV': 4, 'SD': 4, 'AR': 4, 'IS': 4, 'TG': 4, 'RQ': 4, 'TY': 4, 'GL': 4, 'KM': 4, 'SN': 4, 'FT': 4, 'FA': 4, 'LM': 4, 'KD': 4, 'AY': 4, 'QM': 4, 'MT': 4, 'WE': 4, 'FI': 4, 'IA': 4, 'KN': 4, 'SR': 4, 'TW': 4, 'NH': 4, 'HR': 4, 'YR': 4, 'PF': 4, 'RS': 4, 'FG': 3, 'YH': 3, 'HT': 3, 'GR': 3, 'NF': 3, 'KT': 3, 'VT': 3, 'SP': 2, 'FP': 2, 'HM': 2, 'RK': 2, 'KP': 2, 'PG': 2, 'HI': 2, 'HL': 2, 'ST': 2, 'IF': 2, 'TS': 2, 'SW': 2, 'WY': 2, 'YI': 2, 'GK': 2, 'CT': 2, 'SI': 2, 'CH': 2, 'RI': 2, 'RD': 2, 'VE': 2, 'HD': 2, 'DQ': 2, 'KY': 2, 'ET': 2, 'TD': 2, 'FV': 2, 'MH': 2, 'PN': 2, 'TQ': 2, 'HY': 2, 'DY': 2, 'NN': 2, 'QW': 2, 'MY': 2, 'KQ': 2, 'QI': 2, 'SE': 2, 'KH': 2, 'HK': 2, 'PI': 2, 'RG': 2, 'VY': 2, 'YC': 2, 'CI': 2, 'DH': 2, 'PV': 2, 'SA': 2, 'AD': 2, 'LG': 2, 'MN': 2, 'KS': 2, 'IN': 2, 'NG': 2, 'AC': 2, 'FD': 2, 'GP': 2, 'PT': 2, 'VG': 2, 'SS': 2, 'YQ': 2, 'DW': 2, 'VH': 2, 'LD': 2, 'RF': 2, 'IQ': 2, 'FW': 2, 'WV': 2, 'CL': 2, 'CS': 2, 'VQ': 2, 'CK': 2, 'EY': 2, 'YK': 2, 'FF': 2, 'AI': 2, 'MG': 2, 'AE': 2, 'DP': 2, 'RN': 2, 'IP': 2, 'DM': 2, 'TH': 2, 'RY': 2, 'YY': 2, 'NP': 2, 'QA': 2, 'HQ': 2, 'SY': 2, 'RP': 2, 'RH': 1, 'HN': 1}

    expected_kmer_counts2 = {'VL': 4, 'EA': 4, 'LK': 4, 'SE': 3, 'LE': 3, 'KK': 3, 'GA': 3, 'EL': 3, 'LH': 2, 'HV': 2, 'AK': 2, 'KV': 2, 'AD': 2, 'GH': 2, 'DI': 2, 'IL': 2, 'LF': 2, 'FK': 2, 'SH': 2, 'HP': 2, 'KH': 2, 'AE': 2, 'KA': 2, 'AL': 2, 'LG': 2, 'AI': 2, 'AQ': 2, 'KY': 2, 'QG': 2, 'MV': 1, 'LS': 1, 'EG': 1, 'GE': 1, 'EW': 1, 'WQ': 1, 'QL': 1, 'LV': 1, 'VW': 1, 'WA': 1, 'VE': 1, 'DV': 1, 'VA': 1, 'AG': 1, 'HG': 1, 'GQ': 1, 'QD': 1, 'LI': 1, 'IR': 1, 'RL': 1, 'KS': 1, 'PE': 1, 'ET': 1, 'TL': 1, 'EK': 1, 'KF': 1, 'FD': 1, 'DR': 1, 'RF': 1, 'HL': 1, 'KT': 1, 'TE': 1, 'EM': 1, 'MK': 1, 'AS': 1, 'ED': 1, 'DL': 1, 'VG': 1, 'GV': 1, 'VR': 1, 'RV': 1, 'LT': 1, 'TA': 1, 'KG': 1, 'HH': 1, 'HE': 1, 'KP': 1, 'PL': 1, 'LA': 1, 'QS': 1, 'HA': 1, 'AT': 1, 'TK': 1, 'HK': 1, 'KI': 1, 'IP': 1, 'PI': 1, 'IK': 1, 'YL': 1, 'EF': 1, 'FI': 1, 'IS': 1, 'II': 1, 'IH': 1, 'HS': 1, 'SR': 1, 'RH': 1, 'PG': 1, 'GN': 1, 'NF': 1, 'FG': 1, 'DA': 1, 'AM': 1, 'MN': 1, 'NK': 1, 'FR': 1, 'RK': 1, 'KD': 1, 'IA': 1, 'AA': 1, 'YK': 1, 'KE': 1, 'GY': 1, 'YQ': 1}

    expected_kmer_counts3 = {'AL': 6, 'FA': 5, 'MK': 4, 'KL': 4, 'DA': 4, 'TG': 4, 'EL': 4, 'LI': 4, 'DK': 4, 'DD': 3, 'AK': 3, 'DT': 3, 'AS': 3, 'VL': 3, 'LN': 3, 'NP': 3, 'LK': 3, 'SL': 3, 'LR': 3, 'PE': 3, 'GD': 3, 'EV': 3, 'RA': 3, 'GP': 2, 'KT': 2, 'TE': 2, 'KD': 2, 'LE': 2, 'GT': 2, 'TN': 2, 'TV': 2, 'VA': 2, 'PD': 2, 'DE': 2, 'ER': 2, 'RF': 2, 'AF': 2, 'ST': 2, 'KA': 2, 'GV': 2, 'LL': 2, 'ED': 2, 'DL': 2, 'IT': 2, 'TR': 2, 'RD': 2, 'LV': 2, 'VN': 2, 'EK': 2, 'KE': 2, 'LA': 2, 'AD': 2, 'AA': 2, 'IG': 2, 'KK': 2, 'VT': 2, 'TS': 2, 'KR': 2, 'RN': 2, 'IA': 2, 'VV': 2, 'PM': 1, 'EM': 1, 'DF': 1, 'EE': 1, 'EQ': 1, 'QF': 1, 'FD': 1, 'LG': 1, 'GI': 1, 'IF': 1, 'LD': 1, 'NR': 1, 'RT': 1, 'AY': 1, 'YR': 1, 'RP': 1, 'TI': 1, 'IK': 1, 'LT': 1, 'VG': 1, 'LQ': 1, 'QQ': 1, 'QK': 1, 'KS': 1, 'SI': 1, 'IE': 1, 'NQ': 1, 'QR': 1, 'RI': 1, 'TY': 1, 'YT': 1, 'NY': 1, 'YN': 1, 'PI': 1, 'KH': 1, 'HV': 1, 'VD': 1, 'GM': 1, 'MT': 1, 'TL': 1, 'RY': 1, 'YS': 1, 'SD': 1, 'DN': 1, 'NA': 1, 'AQ': 1, 'QN': 1, 'NL': 1, 'IL': 1, 'KQ': 1, 'QI': 1, 'GG': 1, 'ES': 1, 'RK': 1, 'KI': 1, 'FH': 1, 'HP': 1, 'NE': 1, 'PG': 1, 'GE': 1, 'ET': 1, 'TQ': 1, 'QD': 1, 'TA': 1, 'AR': 1, 'LP': 1, 'PS': 1, 'SE': 1, 'RE': 1, 'ID': 1, 'DW': 1, 'WM': 1, 'NT': 1, 'TT': 1, 'IR': 1, 'AG': 1, 'VP': 1, 'DG': 1, 'GW': 1, 'WE': 1, 'GA': 1, 'SY': 1, 'YG': 1, 'ND': 1, 'DI': 1, 'AI': 1, 'II': 1, 'IW': 1, 'WP': 1, 'PP': 1, 'PK': 1, 'KG': 1, 'DP': 1, 'PV': 1, 'AV': 1, 'LS': 1, 'SS': 1, 'SR': 1, 'KY': 1, 'YD': 1, 'AE': 1, 'EA': 1, 'AT': 1, 'TK': 1, 'KV': 1, 'VM': 1, 'NM': 1, 'MN': 1, 'NG': 1, 'GK': 1}

    TestCase().assertDictEqual(kmer_counter(str(fasta_file1), 2), expected_kmer_counts1)
    TestCase().assertDictEqual(kmer_counter(str(fasta_file2), 2), expected_kmer_counts2)
    TestCase().assertDictEqual(kmer_counter(str(fasta_file3), 2), expected_kmer_counts3)

    print(kmer_counter(str(fasta_file1), 2))

def test_main(create_fasta_files, tmp_path):
    
    fasta_file1, fasta_file2, fasta_file3 = create_fasta_files
    output_file = tmp_path / "output.txt"
    
    main(str(fasta_file1),str(fasta_file2), str(fasta_file3), str(output_file))
    
    with open(output_file, "r") as ofile:
        output_content = ofile.read()
    
    expected_output = """test_fasta1.fasta
Number of proteins: 2
Kmer counts: {'VL': 20, 'LE': 19, 'AA': 18, 'TV': 14, 'RL': 14, 'EL': 12, 'TT': 12, 'GT': 12, 'FN': 12, 'QL': 12, 'EK': 12, 'DA': 10, 'LR': 10, 'LL': 10, 'AL': 10, 'LS': 10, 'LF': 10, 'EG': 10, 'SV': 10, 'LV': 10, 'KE': 10, 'DV': 10, 'AN': 10, 'SQ': 10, 'LN': 10, 'VA': 10, 'LI': 9, 'VV': 9, 'GS': 8, 'PE': 8, 'RM': 8, 'IL': 8, 'DD': 8, 'DL': 8, 'VK': 8, 'KR': 8, 'LA': 8, 'FE': 8, 'LK': 8, 'VI': 8, 'RA': 8, 'IV': 8, 'ED': 8, 'FL': 8, 'RV': 8, 'NT': 8, 'VR': 8, 'KV': 8, 'QP': 8, 'IR': 8, 'PS': 8, 'EQ': 8, 'VS': 8, 'LT': 8, 'FK': 7, 'KK': 7, 'TF': 7, 'ES': 6, 'AH': 6, 'RT': 6, 'II': 6, 'DE': 6, 'IK': 6, 'SH': 6, 'RE': 6, 'AK': 6, 'KG': 6, 'NQ': 6, 'QG': 6, 'GE': 6, 'VN': 6, 'NV': 6, 'TL': 6, 'HE': 6, 'GD': 6, 'DF': 6, 'ND': 6, 'PR': 6, 'DN': 6, 'GN': 6, 'NS': 6, 'QK': 6, 'VM': 6, 'MS': 6, 'SG': 6, 'KI': 6, 'TI': 6, 'EP': 6, 'SL': 6, 'AQ': 6, 'QE': 6, 'NK': 6, 'RR': 6, 'LQ': 6, 'LP': 6, 'QF': 6, 'EV': 6, 'ID': 6, 'KL': 6, 'PL': 6, 'SK': 6, 'TA': 6, 'NL': 6, 'KF': 6, 'IY': 5, 'EA': 5, 'AV': 5, 'SF': 4, 'PD': 4, 'MR': 4, 'MI': 4, 'PP': 4, 'GQ': 4, 'QR': 4, 'VD': 4, 'EI': 4, 'YD': 4, 'LH': 4, 'KA': 4, 'AG': 4, 'GV': 4, 'HA': 4, 'GG': 4, 'EE': 4, 'YG': 4, 'VC': 4, 'AP': 4, 'AS': 4, 'NC': 4, 'HF': 4, 'DK': 4, 'NR': 4, 'EH': 4, 'QD': 4, 'VP': 4, 'PA': 4, 'PQ': 4, 'QQ': 4, 'YT': 4, 'TP': 4, 'NE': 4, 'AT': 4, 'DS': 4, 'MM': 4, 'HC': 4, 'CV': 4, 'VF': 4, 'FM': 4, 'MP': 4, 'LC': 4, 'CP': 4, 'TE': 4, 'ER': 4, 'MD': 4, 'YA': 4, 'WA': 4, 'AM': 4, 'MA': 4, 'AF': 4, 'EF': 4, 'FY': 4, 'YV': 4, 'SD': 4, 'AR': 4, 'IS': 4, 'TG': 4, 'RQ': 4, 'TY': 4, 'GL': 4, 'KM': 4, 'SN': 4, 'FT': 4, 'FA': 4, 'LM': 4, 'KD': 4, 'AY': 4, 'QM': 4, 'MT': 4, 'WE': 4, 'FI': 4, 'IA': 4, 'KN': 4, 'SR': 4, 'TW': 4, 'NH': 4, 'HR': 4, 'YR': 4, 'PF': 4, 'RS': 4, 'FG': 3, 'YH': 3, 'HT': 3, 'GR': 3, 'NF': 3, 'KT': 3, 'VT': 3, 'SP': 2, 'FP': 2, 'HM': 2, 'RK': 2, 'KP': 2, 'PG': 2, 'HI': 2, 'HL': 2, 'ST': 2, 'IF': 2, 'TS': 2, 'SW': 2, 'WY': 2, 'YI': 2, 'GK': 2, 'CT': 2, 'SI': 2, 'CH': 2, 'RI': 2, 'RD': 2, 'VE': 2, 'HD': 2, 'DQ': 2, 'KY': 2, 'ET': 2, 'TD': 2, 'FV': 2, 'MH': 2, 'PN': 2, 'TQ': 2, 'HY': 2, 'DY': 2, 'NN': 2, 'QW': 2, 'MY': 2, 'KQ': 2, 'QI': 2, 'SE': 2, 'KH': 2, 'HK': 2, 'PI': 2, 'RG': 2, 'VY': 2, 'YC': 2, 'CI': 2, 'DH': 2, 'PV': 2, 'SA': 2, 'AD': 2, 'LG': 2, 'MN': 2, 'KS': 2, 'IN': 2, 'NG': 2, 'AC': 2, 'FD': 2, 'GP': 2, 'PT': 2, 'VG': 2, 'SS': 2, 'YQ': 2, 'DW': 2, 'VH': 2, 'LD': 2, 'RF': 2, 'IQ': 2, 'FW': 2, 'WV': 2, 'CL': 2, 'CS': 2, 'VQ': 2, 'CK': 2, 'EY': 2, 'YK': 2, 'FF': 2, 'AI': 2, 'MG': 2, 'AE': 2, 'DP': 2, 'RN': 2, 'IP': 2, 'DM': 2, 'TH': 2, 'RY': 2, 'YY': 2, 'NP': 2, 'QA': 2, 'HQ': 2, 'SY': 2, 'RP': 2, 'RH': 1, 'HN': 1}

test_fasta2.fasta
Number of proteins: 1
Kmer counts: {'VL': 4, 'EA': 4, 'LK': 4, 'SE': 3, 'LE': 3, 'KK': 3, 'GA': 3, 'EL': 3, 'LH': 2, 'HV': 2, 'AK': 2, 'KV': 2, 'AD': 2, 'GH': 2, 'DI': 2, 'IL': 2, 'LF': 2, 'FK': 2, 'SH': 2, 'HP': 2, 'KH': 2, 'AE': 2, 'KA': 2, 'AL': 2, 'LG': 2, 'AI': 2, 'AQ': 2, 'KY': 2, 'QG': 2, 'MV': 1, 'LS': 1, 'EG': 1, 'GE': 1, 'EW': 1, 'WQ': 1, 'QL': 1, 'LV': 1, 'VW': 1, 'WA': 1, 'VE': 1, 'DV': 1, 'VA': 1, 'AG': 1, 'HG': 1, 'GQ': 1, 'QD': 1, 'LI': 1, 'IR': 1, 'RL': 1, 'KS': 1, 'PE': 1, 'ET': 1, 'TL': 1, 'EK': 1, 'KF': 1, 'FD': 1, 'DR': 1, 'RF': 1, 'HL': 1, 'KT': 1, 'TE': 1, 'EM': 1, 'MK': 1, 'AS': 1, 'ED': 1, 'DL': 1, 'VG': 1, 'GV': 1, 'VR': 1, 'RV': 1, 'LT': 1, 'TA': 1, 'KG': 1, 'HH': 1, 'HE': 1, 'KP': 1, 'PL': 1, 'LA': 1, 'QS': 1, 'HA': 1, 'AT': 1, 'TK': 1, 'HK': 1, 'KI': 1, 'IP': 1, 'PI': 1, 'IK': 1, 'YL': 1, 'EF': 1, 'FI': 1, 'IS': 1, 'II': 1, 'IH': 1, 'HS': 1, 'SR': 1, 'RH': 1, 'PG': 1, 'GN': 1, 'NF': 1, 'FG': 1, 'DA': 1, 'AM': 1, 'MN': 1, 'NK': 1, 'FR': 1, 'RK': 1, 'KD': 1, 'IA': 1, 'AA': 1, 'YK': 1, 'KE': 1, 'GY': 1, 'YQ': 1}

test_fasta3.fasta
Number of proteins: 1
Kmer counts: {'AL': 6, 'FA': 5, 'MK': 4, 'KL': 4, 'DA': 4, 'TG': 4, 'EL': 4, 'LI': 4, 'DK': 4, 'DD': 3, 'AK': 3, 'DT': 3, 'AS': 3, 'VL': 3, 'LN': 3, 'NP': 3, 'LK': 3, 'SL': 3, 'LR': 3, 'PE': 3, 'GD': 3, 'EV': 3, 'RA': 3, 'GP': 2, 'KT': 2, 'TE': 2, 'KD': 2, 'LE': 2, 'GT': 2, 'TN': 2, 'TV': 2, 'VA': 2, 'PD': 2, 'DE': 2, 'ER': 2, 'RF': 2, 'AF': 2, 'ST': 2, 'KA': 2, 'GV': 2, 'LL': 2, 'ED': 2, 'DL': 2, 'IT': 2, 'TR': 2, 'RD': 2, 'LV': 2, 'VN': 2, 'EK': 2, 'KE': 2, 'LA': 2, 'AD': 2, 'AA': 2, 'IG': 2, 'KK': 2, 'VT': 2, 'TS': 2, 'KR': 2, 'RN': 2, 'IA': 2, 'VV': 2, 'PM': 1, 'EM': 1, 'DF': 1, 'EE': 1, 'EQ': 1, 'QF': 1, 'FD': 1, 'LG': 1, 'GI': 1, 'IF': 1, 'LD': 1, 'NR': 1, 'RT': 1, 'AY': 1, 'YR': 1, 'RP': 1, 'TI': 1, 'IK': 1, 'LT': 1, 'VG': 1, 'LQ': 1, 'QQ': 1, 'QK': 1, 'KS': 1, 'SI': 1, 'IE': 1, 'NQ': 1, 'QR': 1, 'RI': 1, 'TY': 1, 'YT': 1, 'NY': 1, 'YN': 1, 'PI': 1, 'KH': 1, 'HV': 1, 'VD': 1, 'GM': 1, 'MT': 1, 'TL': 1, 'RY': 1, 'YS': 1, 'SD': 1, 'DN': 1, 'NA': 1, 'AQ': 1, 'QN': 1, 'NL': 1, 'IL': 1, 'KQ': 1, 'QI': 1, 'GG': 1, 'ES': 1, 'RK': 1, 'KI': 1, 'FH': 1, 'HP': 1, 'NE': 1, 'PG': 1, 'GE': 1, 'ET': 1, 'TQ': 1, 'QD': 1, 'TA': 1, 'AR': 1, 'LP': 1, 'PS': 1, 'SE': 1, 'RE': 1, 'ID': 1, 'DW': 1, 'WM': 1, 'NT': 1, 'TT': 1, 'IR': 1, 'AG': 1, 'VP': 1, 'DG': 1, 'GW': 1, 'WE': 1, 'GA': 1, 'SY': 1, 'YG': 1, 'ND': 1, 'DI': 1, 'AI': 1, 'II': 1, 'IW': 1, 'WP': 1, 'PP': 1, 'PK': 1, 'KG': 1, 'DP': 1, 'PV': 1, 'AV': 1, 'LS': 1, 'SS': 1, 'SR': 1, 'KY': 1, 'YD': 1, 'AE': 1, 'EA': 1, 'AT': 1, 'TK': 1, 'KV': 1, 'VM': 1, 'NM': 1, 'MN': 1, 'NG': 1, 'GK': 1}

"""
    assert output_content == expected_output


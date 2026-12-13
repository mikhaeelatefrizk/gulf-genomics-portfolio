import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parents[1]))

from annotate_variants import gnomad_one, minimalize, normalize_record


def test_minimalize_snv_and_indel():
    assert minimalize(10, 'A', 'G') == (10, 'A', 'G')
    assert minimalize(10, 'AAC', 'AGC') == (11, 'A', 'G')
    assert minimalize(20, 'AC', 'A') == (20, 'AC', 'A')


def test_normalize_chr_prefix_and_variant_id():
    r = normalize_record({'chrom': 'chr7', 'pos': '117666998', 'id': 'x', 'ref': 'G', 'alt': 'A'}, 'GRCh38')
    assert r['chrom'] == '7'
    assert r['variant_id'] == '7-117666998-G-A'


def test_build_mismatch_is_rejected():
    try:
        normalize_record({'chrom': '7', 'pos': '1', 'id': '.', 'ref': 'A', 'alt': 'G'}, 'GRCh37')
    except ValueError as e:
        assert 'GRCh38' in str(e)
    else:
        raise AssertionError('GRCh37 must be rejected by the tested profile')


class _FakeResponse:
    def __init__(self, body):
        self.body = body
        self.status_code = 200
    def raise_for_status(self):
        return None
    def json(self):
        return self.body


class _FakeSession:
    def __init__(self, body):
        self.body = body
    def request(self, *args, **kwargs):
        return _FakeResponse(self.body)


def test_gnomad_absent_is_not_missing():
    result = gnomad_one(_FakeSession({'errors': [{'message': 'Variant not found'}], 'data': {'variant': None}}), '1-1-A-G', 'gnomad_r4')
    assert result['status'] == 'absent'


def test_gnomad_present_has_integer_counts_and_float_frequency():
    body = {'data': {'variant': {'variant_id': '1-1-A-G', 'genome': {'ac': 1, 'an': 2, 'af': 0.5}, 'exome': None}}}
    result = gnomad_one(_FakeSession(body), '1-1-A-G', 'gnomad_r4')
    assert result['status'] == 'present'
    assert result['genome_ac'] == 1 and result['genome_an'] == 2 and result['genome_af'] == 0.5


def test_server_error_is_missing_not_absent():
    for body in [{'errors':[{'message':'Internal server error'}]}, {'data':None}, {'errors':[{'message':'Invalid query'}]}]:
        assert gnomad_one(_FakeSession(body), '1-1-A-G', 'gnomad_r4')['status']=='missing'


def test_vep_exact_multiallelic_echo_and_no_identifiers():
    from annotate_variants import vep_one
    class Capture:
        def request(self, method, url, **kwargs):
            entries=kwargs['json']['variants']; assert all(x.split()[2]=='.' for x in entries)
            return _FakeResponse([{'input':x,'assembly_name':'GRCh38','transcript_consequences':[{'gene_symbol':x.split()[4]}]} for x in reversed(entries)])
    recs=[normalize_record({'chrom':'1','pos':10,'id':'PRIVATE-ID','ref':'AC','alt':a},'GRCh38') for a in ['A','ACC']]
    v=vep_one(Capture(),recs)
    assert all(v[x['variant_id']]['vep_gene']==x['alt'] for x in recs)


def test_symbolic_alleles_rejected():
    for a in ['<DEL>','*','.','A']:
        try: minimalize(10,'A',a)
        except ValueError: continue
        raise AssertionError('invalid ALT should fail')

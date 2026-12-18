#!/usr/bin/env python3

"""DIVERS (GRCh38).
Usage: python DIVERS.py --input Sample_variants.vcf
Input: tab-delimited, first five columns CHR, POS, ID, REF, ALT; all remaining columns will be kept.
Output: timestamped annotation table and matching .log summary.
Reference: DIVERS_reference.sqlite
"""

from __future__ import annotations
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime
import gzip
import json
from pathlib import Path
import re
import sqlite3
from urllib.parse import quote

__author__ =    "Peng Zhang"
__copyright__ = "Copyright 2026, Laboratory of Human Genetics of Infectious Diseases"
__license__ =   "CC BY-NC-ND 4.0"
__version__ =   "v1.0"

print('-------------------------------------------------')
print('  ####    #####   #   #   #####   ####    #####  ')
print('  #   #     #     #   #   #       #   #   #      ')
print('  #   #     #     #   #   ###     ####     ###   ')
print('  #   #     #      # #    #       #  #        #  ')
print('  ####    #####     #     #####   #   #   #####  ')
print('              Deep Intronic Variants             ')
print('         with Effect on Recursive Splicing       ')
print('--------------------------------------------------\n')

BASES=set('ACGT')
COMP=str.maketrans('ACGTN','TGCAN')

def rc(seq):
    return seq.upper().translate(COMP)[::-1]


def chrom_norm(chrom):
    chrom = chrom.strip()
    if not chrom:
        raise ValueError('Empty chromosome')
    return chrom if chrom.startswith('chr') else 'chr'+chrom


def open_text(path):
    return gzip.open(path, 'rt', encoding='utf8', newline='') if str(path).endswith('.gz') else open(path, 'r', encoding='utf8', newline='')


def variant_id(chrom, pos, ref, alt):
    return f'{chrom_norm(chrom)}_{int(pos)}_{ref.upper()}_{alt.upper()}'


def numeric_snv_key(chrom,pos,ref,alt,chrom_codes):
    code=chrom_codes.get(chrom)
    if code is None or ref not in ALLELE_CODES or alt not in ALLELE_CODES or ref==alt:
        return None
    if not 1<=pos<2**32:
        raise ValueError('Variant position not representable in public reference')
    return (code<<36) | (pos<<4) | (ALLELE_CODES[ref]<<2) | ALLELE_CODES[alt]


def decomposed_variant(pos, ref, alt):
    ref,alt=ref.upper(),alt.upper()
    if not ref or not alt or not set(ref+alt)<=BASES:
        return ('unsupported', None, None, '')
    if len(ref)==len(alt)==1:
        return ('snv',pos,pos,'') if ref!=alt else ('unsupported',None,None,'')
    pre=0
    while pre<min(len(ref),len(alt)) and ref[pre]==alt[pre]: pre+=1
    rs=ref[pre:]; als=alt[pre:]
    while rs and als and rs[-1]==als[-1]:
        rs=rs[:-1]; als=als[:-1]
    if rs and not als:
        return ('del',pos+pre,pos+pre+len(rs)-1,'')
    if als and not rs:
        return ('ins',pos+pre-1,pos+pre-1,als)
    return ('unsupported',None,None,'')


OUT_FIELDS=('GENE RS_CONSEQ ARCH_SCORE EVID_SCORE VAR_TYPE STRAND TRANSCRIPT IVS IVS_LEN '
            'RS_ID RS_TIER RS_CLASS BP_POS PPT_LEN PPT_Y RS_START RS_END RNASEQ ECLIP RNALM PHYLOP PHASTCONS RARE REPEAT').split()

PAYLOAD_FIELDS=('GENE ARCH_SCORE EVID_SCORE TRANSCRIPT IVS IVS_LEN '
                'RS_ID RS_TIER RS_CLASS BP_POS PPT_LEN PPT_Y RS_START RS_END RNASEQ ECLIP RNALM PHYLOP PHASTCONS RARE REPEAT').split()

ALLELE_CODES={'A':0,'C':1,'G':2,'T':3}
KIND_CRYP,KIND_DW5SS,KIND_UP3SS=1,2,3
FEAT_AGGT,FEAT_BP2,FEAT_BP_A=1,2,3
DIST_RE=re.compile(r'^\d+\^?$')


def check_assembly(db,assembly):
    values=dict(db.execute('SELECT name,value FROM metadata'))
    if values.get('assembly')!=assembly:
        raise ValueError(f'Assembly mismatch reference={values.get("assembly")}, input={assembly}')


def read_variants(path, stats):
    with open_text(path) as f:
        header = None
        ncols = None
        for ln, line in enumerate(f, start=1):
            if not line.strip():
                continue
            if line.startswith('##'):
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) < 5:
                raise ValueError(f'{path}:{ln}: expected at least 5 TAB-separated fields (CHR POS ID REF ALT), found {len(fields)}')
            if ncols is None:
                if fields[0].startswith('#') or (fields[0].upper() in ('CHR', 'CHROM') and fields[1].upper() == 'POS'):
                    header = fields
                    ncols = len(header)
                    continue
                ncols = len(fields)
            if len(fields) != ncols:
                raise ValueError(f'{path}:{ln}: expected {ncols} TAB-separated columns, found {len(fields)}')
            if fields[0].startswith('#'):
                raise ValueError(f'{path}:{ln}: unexpected header/comment after variant records')
            chrom, pos_text, vid, ref, alts = fields[:5]

            invalid_required = (
                any(value.strip() in ('', '.') for value in (chrom, pos_text, ref, alts))
                or not pos_text.isdigit() or int(pos_text) < 1
            )
            if invalid_required:
                stats['SKIPPED_INVALID_RECORDS'] += 1
                continue
            tail = fields[5:]
            tail_titles = (header[5:] if header is not None
                           else [f'INPUT_COL_{i}' for i in range(6, ncols+1)])
            alleles = alts.split(',')
            valid_alleles = [a for a in alleles if a.strip() not in ('', '.')]
            if len(valid_alleles) != len(alleles):
                stats['SKIPPED_INVALID_RECORDS'] += 1
            for allele in valid_alleles:
                yield (chrom, int(pos_text), vid, ref, allele, tail, tail_titles)


def input_output_names(path):
    path = Path(path).expanduser().resolve()
    basename = path.name
    lower = basename.lower()
    for ext in ('.vcf.gz', '.tsv.gz', '.txt.gz', '.vcf', '.tsv', '.txt'):
        if lower.endswith(ext):
            stem = basename[:-len(ext)]
            suffix = '.tsv' if ext.startswith('.tsv') else '.txt'
            break
    else:
        stem, suffix = (path.stem, '.txt')
    timestamp = datetime.now().strftime('%m%d%H%M')
    tag = f'{stem}.DIVERS_{timestamp}'

    i = 1
    while True:
        variant_tag = tag if i == 1 else f'{tag}-{i}'
        output = path.with_name(variant_tag + suffix)
        log = path.with_name(variant_tag + '.log')
        if not output.exists() and not log.exists():
            return output, log
        i += 1


def derive_rs_row(rs,conseq,var_type,source):
    values=json.loads(rs['payload'])
    if not isinstance(values,list) or len(values)!=len(PAYLOAD_FIELDS):
        raise ValueError('Unexpected public RS payload schema')
    d=dict(zip(PAYLOAD_FIELDS,values))
    d['STRAND']=rs['strand']
    d['VAR_TYPE']=var_type
    d['RS_CONSEQ']=conseq
    d['RS_SOURCE']=source
    return d


def reference_rs(db,rsid,cache):
    if rsid not in cache:
        db.row_factory=sqlite3.Row
        r=db.execute('SELECT * FROM rs WHERE rsid=?',(rsid,)).fetchone()
        if r is None: raise ValueError(f'Variant lookup references missing numeric RS: {rsid}')
        if len(cache)>40000:cache.clear()
        cache[rsid]=r
    return cache[rsid]


def accepted_cryptic(db,intron_id,data,chrom,var_type):
    parts=data.split('|')
    signed=parts[0]
    if not re.fullmatch(r'[+-]\d+',signed):
        raise ValueError(f'Invalid cryptic 3SS G coordinate: {data}')
    strand=signed[0]
    crs3=int(signed[1:]);crs5=crs3+(1 if strand=='+' else -1)
    aspects=[]
    for p in parts[1:]:
        if not p: continue
        if not (p.startswith('3:') or p.startswith('5:')):
            raise ValueError('Unrecognized cryptic flank: '+p)
        dists=p[2:].split('_')
        if not all(DIST_RE.fullmatch(d) for d in dists):
            raise ValueError('Malformed cryptic distance: '+p)
        label='RS_3SS_cryp:' if p.startswith('3:') else 'RS_5ss_cryp:'
        aspects.append(label+'_'.join(dists))
    if not aspects: return None
    intro=db.execute("""SELECT gene,transcript,ivs,chrom,start,end,length,fallback
                        FROM introns WHERE iid=?""",(intron_id,)).fetchone()
    if intro is None: raise ValueError(f'Cryptic lookup references missing intron: {intron_id}')
    gene,trans,ivs,chr0,istart,iend,ilen,fallback=intro
    if not fallback and chrom_norm(chr0)!=chrom:
        raise ValueError(f'CRYP intron chromosome mismatch: {intron_id}')
    result={k:'.' for k in OUT_FIELDS}
    result.update({'GENE':gene,'TRANSCRIPT':trans,'IVS':ivs,'STRAND':strand,
      'RS_ID':'CRYP','RS_SOURCE':'CRYP','RS_CONSEQ':'|'.join(aspects),
      'ARCH_SCORE':'1','EVID_SCORE':'1','RS_3SS':str(crs3),'RS_5SS':str(crs5),
      'IVS_LEN':'.' if fallback else str(ilen), 'VAR_TYPE':var_type})
    return result


def inserted_motif_preserved(rs,breakpoint,inserted):
    lo,hi=rs['aggt_lo'],rs['aggt_hi']
    if not lo<=breakpoint<hi: return True
    ctx=rs['context'];glo,ghi=rs['context_lo'],rs['context_hi']
    if rs['strand']=='+':
        insertion_index=breakpoint-glo+1
        seq=inserted
    else:
        insertion_index=ghi-breakpoint
        seq=rc(inserted)
    if not 0<insertion_index<len(ctx): raise ValueError('Bad context insertion index')
    mutant=ctx[:insertion_index]+seq+ctx[insertion_index:]
    return 'CAGGT' in mutant or 'TAGGT' in mutant


def annotate_record(db,chrom,pos,ref,alt,chrom_codes,cache,stats):
    kind,a,b,inserted=decomposed_variant(pos,ref,alt)
    if kind=='unsupported':
        stats['UNSUPPORTED_ALLELES']+=1
        return []
    var_type=kind if kind=='snv' else (f'{kind}-{len(inserted) if kind=="ins" else b-a+1}nt')
    results=[]; seen=set()

    def add(rs,conseq):
        uniq=(rs['rsid'],conseq.split(':',1)[0])
        if uniq in seen:return
        seen.add(uniq)
        results.append(derive_rs_row(rs,conseq,var_type,'RS'))

    if kind in ('snv','del'):
        chr_code=chrom_codes.get(chrom)
        rows=(db.execute('SELECT chrom_code,pos,kind,rsid,refbase FROM features WHERE chrom_code=? AND pos BETWEEN ? AND ?',
                         (chr_code,a,b)) if chr_code is not None else ())
        for chromosome,site,feature,key,basecode in rows:
            variant_ref_base=ref if kind=='snv' else ref[site-pos]
            if variant_ref_base!=chr(basecode):
                raise ValueError(f'REF mismatch {chrom}:{site}, input={variant_ref_base} prepared={chr(basecode)}; check assembly/normalization')
            rs=reference_rs(db,key,cache)
            if feature==FEAT_AGGT:
                add(rs,'RS_AGGT_loss')
            elif feature==FEAT_BP_A:
                add(rs,'RS_BP_loss')
            elif feature==FEAT_BP2:
                if kind=='del' or (rs['strand']=='+' and alt in ('A','G')) or (rs['strand']=='-' and alt in ('C','T')):
                    add(rs,'RS_BP_loss')
    
    elif kind=='ins':
        if len(inserted)>20:
            stats['INSERTIONS_OVER_20_EXCLUDED']+=1
        else:
            chr_code=chrom_codes.get(chrom)
            keys=({r[0] for r in db.execute('SELECT rsid FROM features WHERE chrom_code=? AND pos=? AND kind=?',
                                           (chr_code,a,FEAT_AGGT))} if chr_code is not None else set())
            for key in keys:
                rs=reference_rs(db,key,cache)
                if rs['aggt_lo']<=a<rs['aggt_hi']:
                    ctx=rs['context'];original_base=ctx[a-rs['context_lo']] if rs['strand']=='+' else ctx[rs['context_hi']-a]
                    expected=original_base if rs['strand']=='+' else rc(original_base)
                    anchor_i=a-pos
                    if 0<=anchor_i<len(ref) and ref[anchor_i]!=expected:
                        raise ValueError(f'Insertion REF anchor mismatch at {chrom}:{a}')
                    if not inserted_motif_preserved(rs,a,inserted):
                        add(rs,'RS_AGGT_loss')

    if kind=='snv':
        grouped=defaultdict(set)
        cryp=[]
        vkey=numeric_snv_key(chrom,pos,ref,alt,chrom_codes)
        lookup=(db.execute('SELECT kind,target_id,data FROM allele_hits WHERE vkey=?',(vkey,))
                if vkey is not None else ())
        for lookup_kind,target_id,data in lookup:
            if lookup_kind==KIND_CRYP:
                row=accepted_cryptic(db,target_id,data,chrom,var_type)
                if row is not None:
                    cryp.append(row)
                else:
                    stats['CRYP_NO_FLANK_EXCLUDED']+=1
                continue
            if lookup_kind not in (KIND_DW5SS,KIND_UP3SS):
                raise ValueError('Unknown indexed annotation kind: '+str(lookup_kind))
            for dist in data.split('_'):
                if not DIST_RE.fullmatch(dist):
                    raise ValueError('Malformed lookup distance: '+data)
                grouped[(lookup_kind,target_id)].add(dist)
        for (lookup_kind,rsid),distances in grouped.items():
            rs=reference_rs(db,rsid,cache)
            distances=sorted(distances,key=lambda x:(int(x.rstrip('^')),x))
            consequence=('RS_3SS_gain:' if lookup_kind==KIND_UP3SS else 'RS_5SS_gain:')+'_'.join(distances)
            add(rs,consequence)

        grouped_cryp={}
        for row in cryp:
            signature=(row['GENE'],row['TRANSCRIPT'],row['IVS'],row['STRAND'],row['RS_3SS'])
            if signature not in grouped_cryp:
                grouped_cryp[signature]=(row,defaultdict(set))
            base,classes=grouped_cryp[signature]
            for conseq in row['RS_CONSEQ'].split('|'):
                prefix,distances=conseq.split(':',1)
                for dist in distances.split('_'):
                    classes[prefix].add(dist)
        for base,classes in grouped_cryp.values():
            annotation=[]
            for prefix in ('RS_3SS_cryp','RS_5SS_cryp'):
                if classes[prefix]:
                    ds=sorted(classes[prefix],key=lambda x:(int(x.rstrip('^')),x))
                    annotation.append(prefix+':'+'_'.join(ds))
            base['RS_CONSEQ']='|'.join(annotation)
            results.append(base)
    return results


def annotate(args):
    path=Path(default_db()).resolve()
    if not path.is_file():
        raise FileNotFoundError(f'Prebuilt DIVERS reference is missing: {path}. Download/build the reference database first.')

    db=sqlite3.connect('file:'+quote(str(path),safe='/')+'?mode=ro',uri=True)
    check_assembly(db,'GRCh38')
    metadata=dict(db.execute('SELECT name,value FROM metadata'))

    if metadata.get('ready_for_annotation') != '1' or metadata.get('reference_layout') != 'DIVERS-DB-v1':
        raise RuntimeError('Incompatible reference database. Please download the DIVERS v1.0 reference.')
    chrom_codes=dict(db.execute('SELECT chrom,code FROM chrom_codes'))

    try:
        db.execute('SELECT 1 FROM allele_hits LIMIT 1').fetchone()
    except sqlite3.OperationalError as exc:
        raise RuntimeError('Prebuilt DIVERS database lacks the allele_hits table; obtain a complete released reference.') from exc

    db.execute('PRAGMA temp_store=FILE')
    db.execute('CREATE TEMP TABLE annotation_counts(var TEXT PRIMARY KEY, n INTEGER NOT NULL)')
    stats=Counter();cache={};header_written=False
    output_path, log_path = input_output_names(args.input)

    with open(output_path,'w',encoding='utf8',newline='') as output:
        writer=csv.writer(output,delimiter='\t',lineterminator='\n')
        for chrom,pos,vid,ref,alt,tail,tail_titles in read_variants(args.input, stats):
            if not header_written:
                writer.writerow(['CHR','POS','ID','REF','ALT']+OUT_FIELDS+tail_titles)
                header_written=True

            chrom=chrom_norm(chrom);ref=ref.upper();alt=alt.upper()
            key=variant_id(chrom,pos,ref,alt)
            stats['INPUT_ALLELE_RECORDS']+=1
            rows=annotate_record(db,chrom,pos,ref,alt,chrom_codes,cache,stats)

            if rows:
                stats['ANNOTATED_ALLELE_RECORDS']+=1
                db.execute('''INSERT INTO annotation_counts(var,n) VALUES(?,?)
                              ON CONFLICT(var) DO UPDATE SET n=MAX(n,excluded.n)''',
                           (key,len(rows)))
                for d in rows:
                    writer.writerow([chrom,pos,vid,ref,alt]+[d.get(k,'.') for k in OUT_FIELDS]+tail)
                    stats['OUTPUT_ASSOCIATION_ROWS']+=1
                    if d['RS_SOURCE'] == 'CRYP':
                        stats['MECHANISM_RS_CRYP'] += 1
                        if 'RS_3SS_cryp:' in d['RS_CONSEQ']:
                            stats['CRYP_WITH_UP3SS'] += 1
                        if 'RS_5SS_cryp:' in d['RS_CONSEQ']:
                            stats['CRYP_WITH_DW5SS'] += 1
                    else:
                        stats['MECHANISM_'+d['RS_CONSEQ'].split(':', 1)[0]] += 1
                if len(rows)>1: stats['INPUT_ALLELES_WITH_MULTI_ASSOCIATIONS']+=1

        if not header_written:
            titles=[]
            with open_text(args.input) as src:
                for line in src:
                    if not line.strip() or line.startswith('##'):
                        continue
                    cells = line.rstrip('\r\n').split('\t')
                    if len(cells) >= 5 and (cells[0].startswith('#') or not cells[1].isdigit()):
                        titles = cells[5:]
                    break
            writer.writerow(['CHR','POS','ID','REF','ALT']+OUT_FIELDS+titles)

    unique_annotated, single_annotated, multiple_annotated = db.execute(
        "SELECT COUNT(*), SUM(CASE WHEN n=1 THEN 1 ELSE 0 END), "
        "SUM(CASE WHEN n>1 THEN 1 ELSE 0 END) FROM annotation_counts"
    ).fetchone()

    summary = (
        "DIVERS_v1.0 (2026)\n"
        "ASSEMBLY: GRCh38\n"
        f"Input: {Path(args.input).name}\n"
        f"Output: {output_path.name}\n\n"
        f"Input variants: {stats['INPUT_ALLELE_RECORDS']:,}\n"
        f"Output variants: {unique_annotated:,}\n"
        f"Output variants (uni-annot): {single_annotated or 0:,}\n"
        f"Output variants (mul-annot): {multiple_annotated or 0:,}\n"
        f"Output annotations: {stats['OUTPUT_ASSOCIATION_ROWS']:,}\n"
        f"Invalid input records: {stats['SKIPPED_INVALID_RECORDS']:,}\n\n"
        f"RS_AGGT_loss: {stats['MECHANISM_RS_AGGT_loss']:,}\n"
        f"RS_BP_loss: {stats['MECHANISM_RS_BP_loss']:,}\n"
        f"RS_3SS_gain: {stats['MECHANISM_RS_3SS_gain']:,}\n"
        f"RS_5SS_gain: {stats['MECHANISM_RS_5SS_gain']:,}\n"
        f"RS_3SS_cryp: {stats['CRYP_WITH_UP3SS']:,}\n"
        f"RS_5SS_cryp: {stats['CRYP_WITH_DW5SS']:,}\n\n"
    )
    with open(log_path,'w',encoding='utf8') as f:
        f.write(summary)
    db.close()
    print(summary, end='')
    if stats['SKIPPED_INVALID_RECORDS']:
        print(f"WARNING: {stats['SKIPPED_INVALID_RECORDS']:,} invalid input records.")


def default_db():
    here=Path(__file__).resolve().parent
    for parent in (here, here/'reference'):
        db=parent/'DIVERS_reference.sqlite'
        if db.is_file():
            return str(db)
    return str(here/'DIVERS_reference.sqlite')


def main():
    p=argparse.ArgumentParser(description='DIVERS GRCh38 variant annotation: '
                                          'input requires CHR POS ID REF ALT as its first five tab-delimited columns.')
    p.add_argument('--input',required=True,help='Input VCF(.gz) or TSV/TXT(.gz) with first five columns CHR POS ID REF ALT')
    args=p.parse_args()
    if not Path(args.input).is_file():
        p.error(f'Input file not found: {args.input}')
    annotate(args)


if __name__=='__main__':
    main()

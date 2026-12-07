"""Independent focal BAM recount retaining the continuous aligned 3' end and upstream reach."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import gzip
import struct
import numpy as np
import pandas as pd

src=Path(__file__).resolve().parents[1]/'source_data'
T=92055053  # common terminal splice boundary, negative-strand GENCODE M21 models
P,D=92054499,92052163
EDGE={(92058070,92063336),(92063435,92064324)};SKIP=(92058070,92064324)
def scan(path):
    rows=[];total=0
    with gzip.open(path,'rb') as f:
        def integer():return struct.unpack('<i',f.read(4))[0]
        assert f.read(4)==b'BAM\x01';f.read(integer());refs=[]
        for _ in range(integer()):refs.append(f.read(integer())[:-1].decode());integer()
        ref5=refs.index('chr5')
        while buf:=f.read(4):
            n=struct.unpack('<i',buf)[0];row=f.read(n);total+=1;assert len(row)==n
            ref,pos,bin_mq,flags,qlen=struct.unpack_from('<iiIIi',row)
            if ref!=ref5 or not T-1000000<=pos<T or (flags>>16)&3844 or (bin_mq>>8)&255<30:continue
            cnt=flags&65535;nname=bin_mq&255
            cigar=struct.unpack_from('<'+'I'*cnt,row,32+nname)
            cursor=pos;gaps=[];edges=set()
            for i,v in enumerate(cigar):
                op=v&15;size=v>>4
                if op==3:
                    gaps.append((cursor,cursor+size))
                    if i and i+1<cnt and (cigar[i-1]&15) in (0,7,8) and (cigar[i+1]&15) in (0,7,8) and min(cigar[i-1]>>4,cigar[i+1]>>4)>=8:edges.add(gaps[-1])
                if op in (0,2,3,7,8):cursor+=size
            if not gaps or gaps[0][0]!=T:continue
            if SKIP in edges and not EDGE.intersection(edges):route='skip'
            elif EDGE<=edges and SKIP not in edges:route='include'
            else:continue
            clip=cigar[0]>>4 if cigar[0]&15==4 else 0
            seqoff=32+nname+4*cnt
            tail=clip>=10 and sum(((row[seqoff+i//2]>>(4 if i%2==0 else 0))&15)==8 for i in range(clip-10,clip))>=8
            rows.append([path.stem,row[32:31+nname].decode(),route,pos,cursor,qlen,clip,tail])
    return path.stem,total,rows
def genome_sides(x):
    # Negative strand: genomic [x,x+50) is upstream of the interbase end.
    p=Path('analysis/tissue_switches/heart_reference/genome.fa')
    idx=pd.read_table(str(p)+'.fai',header=None,index_col=0)
    _,offset,w,step=map(int,idx.loc['chr5']);pos=lambda k:offset+k//w*step+k%w
    with p.open('rb') as f:
        f.seek(pos(x-20));s=b''.join(f.read(pos(x+50)-pos(x-20)).upper().split()).decode()
    seq=s.translate(str.maketrans('ACGT','TGCA'))[::-1]
    return seq[:50],seq[50:]
def report(m):
    mf=pd.read_table(src/'G3bp2_by_file.tsv').set_index('file')
    rows=[];peaks=[]
    for end,ref in [('proximal',P),('distal',D)]:
        s=m[m.end_3prime.sub(ref).abs()<=250];peak=int(s.end_3prime.value_counts().index[0])
        for definition,x in [('M21',ref),('mode',peak)]+([('curated_RefSeq',92052144)] if end=='distal' else []):
            for r in [5,10,25,50,100,250]:
                sub=m[m.end_3prime.sub(x).abs()<=r]
                table=sub.groupby(['file','route']).size().unstack(fill_value=0).reindex(index=mf.index,columns=['include','skip'],fill_value=0)
                for f,row in table.iterrows():rows.append([end,definition,x,r,f,int(row['include']),int(row['skip'])])
                if r==50 and definition=='M21':
                    assert np.array_equal(table.to_numpy(),mf[['SI','SS'] if end=='proximal' else ['LI','LS']].to_numpy())
            up,down=genome_sides(x)
            hexes=[(up.find(m),m) for m in ['AATAAA','ATTAAA'] if m in up]
            peaks.append([end,definition,x,ref-x,len(s),int(s.end_3prime.eq(x).sum()),up,down,down.count('A'),max(map(len,down.replace('C',' ').replace('G',' ').replace('T',' ').split()),default=0),','.join(f'{motif}@{off-50}' for off,motif in hexes) or 'none'])
    pd.DataFrame(rows,columns='end reference boundary radius file include skip'.split()).to_csv(src/'g3bp2_endpoint_windows.tsv',sep='\t',index=False)
    peakframe=pd.DataFrame(peaks,columns='end reference boundary offset_in_transcription reads_in_M21_250 reads_exact upstream50 downstream20 downstream_A longest_A canonical_hexamer'.split())
    peakframe.to_csv(src/'g3bp2_end_context.tsv',sep='\t',index=False);print(peakframe.to_string(index=False))
if __name__=='__main__':
    dest=src/'g3bp2_alignment_ends.tsv.gz'
    paths=[p for name in ['fn1_long_read_bams','tjp2_long_reads'] for p in (Path('analysis_cache')/name).glob('*.bam')]
    manifest=pd.read_table(src/'encode_bam_manifest.tsv').set_index('file')
    assert set(p.stem for p in paths)==set(manifest.index)
    rows=[]
    with ProcessPoolExecutor(4) as e:
        for f,total,observations in e.map(scan,paths):
            assert manifest.loc[f,'records']==total;rows+=observations;print(f,total,len(observations),flush=True)
    m=pd.DataFrame(rows,columns='file read route end_3prime end_5prime query_length terminal_softclip tail'.split())
    assert not m.duplicated(['file','read']).any()
    m.to_csv(dest,sep='\t',index=False);report(m)

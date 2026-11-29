#!/usr/bin/env python3
"""Synthetic paired-construct trim -> CR clipping -> sample MEX validation."""
import argparse,csv,hashlib,json,random,subprocess
from pathlib import Path

def main():
 p=argparse.ArgumentParser();p.add_argument('--star',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
 out=a.out.resolve();out.mkdir(parents=True,exist_ok=False);star=a.star.resolve();commands=[]
 def run(label,cmd,error=None):
  commands.append({'label':label,'argv':[str(x) for x in cmd]})
  with (out/(label+'.log')).open('w') as f:r=subprocess.run(commands[-1]['argv'],stdout=f,stderr=subprocess.STDOUT)
  commands[-1]['exit_code']=r.returncode;(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
  if error:assert r.returncode and error in (out/(label+'.log')).read_text(),label
  else:assert r.returncode==0,label
 rng=random.Random(88229);genome=''.join(rng.choices('ACGT',k=16000));rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
 # A GT..AG intron at 9000-9500, away from the other reads, for the BySJout checks.
 donor,acceptor=9000,9500;genome=genome[:donor]+'GT'+genome[donor+2:acceptor-2]+'AG'+genome[acceptor:]
 (out/'genome.fa').write_text('>test\n'+genome+'\n');(out/'genes.gtf').write_text('test\ttest\texon\t501\t15000\t.\t+\t.\tgene_id "G"; transcript_id "G.1"; gene_name "G";\n')
 (out/'index').mkdir();run('index',[star,'--runMode','genomeGenerate','--genomeDir',out/'index','--genomeFastaFiles',out/'genome.fa','--sjdbGTFfile',out/'genes.gtf','--sjdbOverhang','49','--genomeSAindexNbases','3','--genomeChrBinNbits','12','--runThreadN','1','--outFileNamePrefix',str(out/'index_')])
 b1=['ACGTACGT','TGCATGCA'];b2='GACTGACT';b3='CTAGCTAG';link1=''.join(rng.choices('ACGT',k=30));link2=''.join(rng.choices('ACGT',k=22))
 for filename,seqs in [('r1.txt',b1),('r2.txt',[b2]),('r3.txt',[b3])]: (out/filename).write_text('\n'.join(seqs)+'\n')
 (out/'samples.tsv').write_text('round1_sequence\tsample\n'+b1[0]+'\tA\n'+b1[1]+'\tB\n')
 rows=[];expected={};tso='AAGCAGTGGTATCAACGCAGAGTACATGGG'
 for j,bc in enumerate(b1):
  for k,kind in enumerate(['clean','readthrough','tso_polyA','short_partial','empty','uncertain','wrong_mate','mismatch']):
   umi=''.join(rng.choices('ACGT',k=10));r2=umi+b3+link1+b2+link2+bc;tail=rc(r2);bio=genome[2000+j*2000+k*200:2151+j*2000+k*200]
   if kind=='clean':r1=bio
   elif kind=='tso_polyA':r1=(tso+bio[:60]+'A'*12+tail)[:151]
   elif kind=='short_partial':r1=bio[:75]+tail[:10]
   elif kind=='empty':r1=tail
   elif kind=='uncertain':r1=(bio[:75]+tail)[:151];r2=r2[:65]+'N'+r2[66:]
   elif kind=='wrong_mate':r1=(bio[:75]+rc(r2[:-8]+b1[1-j]))[:151]
   elif kind=='mismatch':
    tail=tail[:15]+('A' if tail[15]!='A' else 'C')+tail[16:];r1=(bio[:75]+tail)[:151]
   else:r1=(bio[:75]+tail)[:151]
   rows.extend([(f'{j}_{kind}_{n}',r1,r2) for n in range(3)])
  expected[bc+b2+b3]=5
 for end in [1,2]:
  with (out/f'R{end}.fastq').open('w') as f:
   for name,r1,r2 in rows:
    seq=[r1,r2][end-1];f.write(f'@{name}\n{seq}\n+\n'+('I'*len(seq))+'\n')
 common=[star,'--genomeDir',out/'index','--readFilesIn',out/'R1.fastq',out/'R2.fastq','--soloSplitseqMode','Fixed','--soloSplitseqWhitelist',out/'r1.txt',out/'r2.txt',out/'r3.txt','--soloSplitseqCBposition','78_8','48_8','10_8','--soloSplitseqUMIposition','0_10','--soloSplitseqSampleMap',out/'samples.tsv','--soloCellFilter','None','--soloStrand','Forward','--soloFeatures','GeneFull','--soloUMIdedup','1MM_All','--soloCrMultimapRescue','yes','--outSAMtype','None','--clipAdapterType','CellRanger4','--clip3pPolyG','yes','--outFilterScoreMin','30']
 def matrix(path):
  bars=(path/'barcodes.tsv').read_text().splitlines();counts={}
  lines=[l for l in (path/'matrix.mtx').read_text().splitlines() if not l.startswith('%')]
  for l in lines[1:]:i,j,v=l.split();counts[bars[int(j)-1]]=counts.get(bars[int(j)-1],0)+int(v)
  return counts
 results={}
 def final_log(target):
  return {k.strip():v.strip() for k,v in (l.split('|',1) for l in (target/'Log.final.out').read_text().splitlines() if '|' in l)}
 for name,extra in [('baseline',['--runThreadN','1']),('trim',['--runThreadN','1','--soloSplitseqTrimAdapter','56_30','--soloSplitseqTrimMinOverlap','21']),('trim_threads2',['--runThreadN','2','--soloSplitseqTrimAdapter','56_30','--soloSplitseqTrimMinOverlap','21'])]:
  target=out/name;target.mkdir();run(name,common+extra+['--trimQcJson',target/'trim_qc.json','--outFileNamePrefix',str(target)+'/'])
  # The trim QC report sees R1 after construct removal, so it must say so.
  stage=json.loads((target/'trim_qc.json').read_text())['stage'];assert stage==('raw' if name=='baseline' else 'trimmed'),(name,stage)
  if name!='baseline':assert final_log(target)['Reads processed for trimming']==str(len(rows)),(name,final_log(target))
  actual=matrix(target/'Solo.out/GeneFull/raw');want={bc:2 for bc in expected} if name=='baseline' else expected
  assert actual==want,(name,actual,want)
  for sample,bc in zip(['A','B'],b1):assert matrix(target/f'Solo.out/GeneFull/samples/{sample}/raw')=={bc+b2+b3:want[bc+b2+b3]}
  results[name]=actual
 metrics=[(out/n/'Solo.out/Splitseq.metrics.tsv').read_bytes() for n in ['baseline','trim','trim_threads2']];assert metrics[0]==metrics[1]==metrics[2]
 for label,extra,error in [('invalid_geometry',['--soloSplitseqTrimAdapter','56_bad'],'offset_length'),('invalid_overlap',['--soloSplitseqTrimAdapter','56_30','--soloSplitseqTrimMinOverlap','31'],'minimum adapter overlap'),('double_trimming',['--soloSplitseqTrimAdapter','56_30','--trimCutadapt','Yes'],'do not combine')]:
  target=out/label;target.mkdir();run(label,common+extra+['--outFileNamePrefix',str(target)+'/'],error)
 # --outFilterType BySJout holds reads with novel junctions and maps them again
 # in a second stage. Trimming statistics must count each read once.
 sj_rows=[]
 for j,bc in enumerate(b1):
  for kind in ['sj_readthrough','sj_plain','clean']:
   for n in range(3 if kind!='clean' else 2):
    umi=''.join(rng.choices('ACGT',k=10));r2=umi+b3+link1+b2+link2+bc
    spliced=genome[donor-40+n:donor]+genome[acceptor:acceptor+35+n]
    r1={'sj_readthrough':(spliced+rc(r2))[:151],'sj_plain':spliced,'clean':genome[6000+j*500+n*100:6151+j*500+n*100]}[kind]
    sj_rows.append((f'sj{j}_{kind}_{n}',r1,r2))
 for end in [1,2]:
  with (out/f'SJ{end}.fastq').open('w') as f:
   for name,r1,r2 in sj_rows:
    seq=[r1,r2][end-1];f.write(f'@{name}\n{seq}\n+\n'+('I'*len(seq))+'\n')
 sj_common=[out/'SJ1.fastq' if x==out/'R1.fastq' else out/'SJ2.fastq' if x==out/'R2.fastq' else x for x in common]
 target=out/'bysjout_trim';target.mkdir()
 run('bysjout_trim',sj_common+['--runThreadN','2','--soloSplitseqTrimAdapter','56_30','--outFilterType','BySJout','--outFileNamePrefix',str(target)+'/'])
 # The junction passed the filter, so the held spliced reads were mapped and counted in stage 2.
 held='Detected 1 novel junctions that passed filtering';log=final_log(target)
 assert held in (target/'Log.out').read_text(),'no junction passed the BySJout filter'
 assert log['Number of input reads']==log['Reads processed for trimming']==str(len(sj_rows)),log
 assert matrix(target/'Solo.out/GeneFull/raw')=={bc+b2+b3:8 for bc in b1},matrix(target/'Solo.out/GeneFull/raw')
 # The general-purpose --trimCutadapt path shares the counters.
 target=out/'bysjout_cutadapt';target.mkdir()
 run('bysjout_cutadapt',[star,'--genomeDir',out/'index','--readFilesIn',out/'SJ1.fastq','--trimCutadapt','Yes','--outFilterType','BySJout','--outSAMtype','None','--runThreadN','2','--outFileNamePrefix',str(target)+'/'])
 log=final_log(target)
 assert held in (target/'Log.out').read_text(),'no junction passed the BySJout filter'
 # 6 spliced reads mapped in stage 2 plus 4 clean reads; read-through reads stay too short.
 assert log['Uniquely mapped reads number']=='10',log
 assert log['Number of input reads']==log['Reads processed for trimming']==str(len(sj_rows)),log
 (out/'PASS.json').write_text(json.dumps({'status':'PASS','star_sha256':hashlib.sha256(star.read_bytes()).hexdigest(),'seed':88229,'reads':len(rows),'expected':expected,'results':results,'barcode_metrics_identical':True},indent=2)+'\n');print('PASS',out)
if __name__=='__main__':main()

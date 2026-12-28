# dp_genes.sh 1.0.0, 2026-12-27. Authors: Katharina E. Hayer (Nina) and Claude (Anthropic), co-created.
# DN vs DP at two genes induced at DP (Cd4, Cd8a) and three housekeeping
# controls, in three runs. Reads the p-value tables only. ASCII-only.
W=/mnt/isilon/bassing_lab/integration_paper/bearing/workflow
printf "run\tgene\ttested\tp<0.05\tBH\tDP-higher\tbest_p\tpct_RNA\n"
for R in old=results_prior1_n100_l1 newlibs=results_dn_r67_ctcf0821_prior1_n100_l1 logRNA=results_dn_r67_ctcf0821_prior1_n100_l1_log1prna; do
awk -F'\t' -v run=${R%%=*} 'function a(x){return x<0?-x:x}
BEGIN{g[1]="Cd4";ch[1]="chr6";s[1]=124835319;e[1]=124917623
 g[2]="Cd8a";ch[2]="chr6";s[2]=71301306;e[2]=71451292
 g[3]="Gapdh";ch[3]="chr6";s[3]=125152671;e[3]=125178991
 g[4]="Actb";ch[4]="chr5";s[4]=142895429;e[4]=142914439
 g[5]="Emc7";ch[5]="chr2";s[5]=112416251;e[5]=112507459
 for(i=1;i<=5;i++)bp[i]=1}
NR==1{for(i=1;i<=NF;i++){c[$i]=i; if($i ~ /^significant_fdr/)sg=i}; next}
{for(i=1;i<=5;i++) if($1==ch[i] && $3>s[i] && $2<e[i]){
  n[i]++; p=$c["pval"]+0; if(p<bp[i])bp[i]=p
  if(p<0.05){k[i]++; if($c["direction"]=="-")d[i]++}
  if($sg==1)b[i]++
  r=a($c["kl_2"])+a($c["kl_3"]); rna[i]+=r
  all[i]+=r+a($c["kl_1"])+a($c["kl_4"])+a($c["kl_5"])+a($c["kl_6"])}}
END{for(i=1;i<=5;i++) printf "%s\t%s\t%d\t%d\t%d\t%d\t%.2g\t%.1f\n", run,g[i],n[i],k[i],b[i],d[i],bp[i],(all[i]>0?100*rna[i]/all[i]:0)}' $W/${R#*=}/pvalue/diff_DN_vs_DP.stats.tsv
done

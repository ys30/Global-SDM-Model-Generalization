# Assemble supplementary tables without transcribing numerical results.
dir.create("results/supplement",recursive=TRUE,showWarnings=FALSE)
spec<-data.frame(table=sprintf("S%02d",1:18),path=c("pa/rr.csv","pa/global.csv","pa/ci.csv","po/region.csv","po/contrasts.csv","nested/rr.csv","nested/ci.csv","buffer/summary.csv","maxent/global.csv","maxent/region.csv","maxent/contrasts.csv","hierarchical/region.csv","hierarchical/contrasts.csv","selection/contrasts.csv","selection/prediction_global.csv","mechanism/intervals.csv","regression/fit_diagnostics.csv","regression/coefficients.csv"),description=c("PA regional metrics","PA global metrics","PA paired contrasts","PO regional AUC","PO paired contrasts","Nested regional AUC","Nested tuning contrasts","Buffer mechanism contrasts","MaxEnt factorial global AUC","MaxEnt factorial regional AUC","MaxEnt factorial contrasts","Hierarchical regional AUC","Hierarchical contrasts","Selector paired contrasts","Selector prediction errors","Novelty coefficient uncertainty","Novelty regression diagnostics","Novelty leave-region coefficients"))
for(i in seq_len(nrow(spec))){
 f<-file.path("inputs",spec$path[i]);stopifnot(file.exists(f))
 d<-read.csv(f,check.names=FALSE);stopifnot(nrow(d)>0)
 if(spec$table[i]=="S16")stopifnot(nrow(d)==25,!anyDuplicated(d[c("model","term")]))
 if(spec$table[i]=="S11")stopifnot(nrow(d)==27)
 if(spec$table[i]=="S03")stopifnot(nrow(d)==15)
 if(spec$table[i]=="S14")stopifnot(nrow(d)==12)
 dest<-paste0(spec$table[i],"_",gsub("[^a-z0-9]+","_",tolower(spec$description[i])),".csv")
 write.csv(d,file.path("results/supplement",dest),row.names=FALSE)
 spec$rows[i]<-nrow(d);spec$filename[i]<-dest
}
write.csv(spec,"results/supplement/table_index.csv",row.names=FALSE)
writeLines(c("All tables are machine-generated from pinned workflow artifacts.","PA, PO, nested and pilot modules have different matched populations; do not pool their means.","Intervals are conditional species-bootstrap summaries, exploratory and not multiplicity adjusted.","Historical numeric-only OOF diagnostic excluded from this final table batch pending explicit version labeling."),"results/supplement/README.txt")
print(spec)

suppressPackageStartupMessages({library(data.table); library(mgcv)})
V2_FIELDS <- c("road_mean","road_relative_iqr","walkability_global_z","NDVI",
  "ssx_choice_r5000","BD200","poi_density_500m","poi_type_mix_500m",
  "distance_to_branch_m","mapped_terminal_branch","isovist_fraction",
  "Pop_Female_20_50","gdp_2022","tavg","prcp","wspd","pres","rhum")
V2_WEATHER <- c("tavg","prcp","wspd","pres","rhum")

v2_sha <- function(path) {
  # Stream the actual bytes: NAS owner SID lookup can make file.access false
  # even when the authenticated connection can read the file normally.
  connection<-file(path,open="rb");on.exit(close(connection))
  unclass(as.character(openssl::sha256(connection)))
}

v2_record <- function(path) list(path=normalizePath(path,winslash="/",mustWork=TRUE),sha256=v2_sha(path))

v2_attach_folds <- function(d,root,required) {
  path<-file.path(root,"inputs/FOLD_MAP.csv")
  if(!file.exists(path)) {
    if(required)stop("FOLD_MAP.csv required for CV/paired FRW.")
    d[,fold_id:=NA_integer_];return(list(data=d,identity=NULL,blocks=sort(unique(d$spatial_block_2km))))
  }
  f<-fread(path,colClasses=c(city="character",grid_id="character",spatial_block_2km="character",spatial_block_5km="character"))
  if(!all(c("city","grid_id","fold_id","spatial_block_2km")%in%names(f))||anyDuplicated(f[,.(city,grid_id)]))
    stop("Invalid fold map keys.")
  f[,fold_id:=as.integer(fold_id)]
  if(any(!is.na(f$fold_id)&!f$fold_id%in%1:5))stop("Fold ID outside 1..5.")
  token<-function(value,city) {
    # Legacy tables can carry city:i:j, city::i:j, or city::city:i:j.
    # Remove only repeated copies of the row's own city, preserving spatial indices.
    value<-as.character(value)
    for(pass in 1:8) {
      hit<-startsWith(value,paste0(city,":"))
      if(!any(hit))break
      value[hit]<-sub("^:+","",substring(value[hit],nchar(city[hit])+1L))
    }
    if(anyNA(value)||any(!nzchar(value)))stop("Missing/empty block spatial token.")
    value
  }
  map_row<-f[d,on=.(city,grid_id),which=TRUE]
  if(anyNA(map_row))stop("Observed grid absent from the canonical fold/block registry.")
  for(b in c("spatial_block_2km","spatial_block_5km")) {
    if(!b%in%names(f))stop("Fold registry missing canonical block: ",b)
    original_token<-token(d[[b]],d$city);canonical_token<-token(f[[b]],f$city)
    if(any(original_token!=canonical_token[map_row]))
      stop("Source/fold spatial indices disagree for ",b,"; do not repair by label alone.")
    # One registry row per city-grid plus equality on EVERY date verifies that all
    # repeated grid-days keep identical physical block indices before canonicalizing.
    set(f,j=b,value=paste(f$city,canonical_token,sep="::"))
    set(d,j=b,value=f[[b]][map_row])
  }
  set(d,j="fold_id",value=f$fold_id[map_row])
  if(required&&anyNA(d$fold_id))stop("Missing fold assignment in requested training/validation cohort.")
  # Pair all scopes, sexes and dates by one globally ordered block registry.
  list(data=d,identity=v2_record(path),blocks=sort(unique(f$spatial_block_2km)))
}

v2_scale <- function(d,scaling) {
  for(j in seq_len(nrow(scaling))) {
    r<-scaling[j]
    if(!is.finite(r$sample_sd)||r$sample_sd<=0)stop("Invalid scale: ",r$field)
    set(d,j=paste0("z_",r$field),value=(d[[r$field]]-r$center)/r$sample_sd)
  }
  d
}

v2_weights <- function(d,rep,blocks) {
  if(rep==0L)return(rep.int(1,nrow(d)))
  set.seed(20261102L+as.integer(rep));w<-rgamma(length(blocks),shape=1,rate=1);w<-w/mean(w)
  index<-match(d$spatial_block_2km,blocks)
  if(anyNA(index))stop("FRW block missing from the global registry.")
  w[index]
}

v2_formula <- function(architecture,k,controls,ncity) {
  baseline<-if(architecture=="city_deviation"||ncity==1L)"1"else"0+city_fac"
  terms<-c(baseline,controls,sprintf("s(z_road_mean,k=%d,bs='cr')",k),"s(date_num,k=5,bs='cr')")
  if(architecture=="city_deviation") {
    if(ncity<2L)stop("City deviation requires at least two estimable cities.")
    terms<-c(terms,sprintf("s(city_fac,z_road_mean,k=%d,bs='sz',xt=list(bs='cr'),id='dev')",k))
  }
  as.formula(paste("y~",paste(terms,collapse="+")),env=asNamespace("mgcv"))
}

v2_rank <- function(d,controls,architecture,ncity) {
  terms<-c(if(architecture=="city_deviation"||ncity==1L)"1"else"0+city_fac",controls)
  f<-as.formula(paste("~",paste(terms,collapse="+")));R<-NULL
  for(first in seq.int(1L,nrow(d),by=5000L)) {
    X<-model.matrix(f,data=as.data.frame(d[seq.int(first,min(nrow(d),first+4999L))]))
    qrX<-qr(if(is.null(R))X else rbind(R,X),LAPACK=TRUE)
    R<-qr.R(qrX)[,order(qrX$pivot),drop=FALSE]
  }
  z<-qr(R,tol=1e-9,LAPACK=FALSE);p<-ncol(R)
  list(rank=z$rank,p=p,aliases=if(z$rank<p)colnames(R)[z$pivot[seq.int(z$rank+1L,p)]]else character())
}

prepare_sex <- function(wide,sex) {
  controls<-c(paste0("z_",setdiff(V2_FIELDS,"road_mean")),"is_weekend")
  cols<-c("city","grid_id","spatial_block_2km","date_num","fold_id",controls,"z_road_mean")
  d<-copy(wide[,cols,with=FALSE]);d[,y:=wide[[paste0("y_",sex)]]]
  d[,case_weight:=wide$case_weight]
  train<-if(job$fold=="all")rep.int(TRUE,nrow(d))else d$fold_id!=as.integer(job$fold)
  tab<-d[,.(n=.N,n_positive=sum(y>0),PA_sum=sum(y),unique_L=uniqueN(z_road_mean),
    blocks=uniqueN(spatial_block_2km)),by=.(city,training=train)]
  trainstats<-tab[training==TRUE]
  trainstats[,status:=ifelse(n_positive==0,"all_zero_FE_boundary","estimable_mean_cell")]
  tab[,status:=ifelse(training,ifelse(n_positive==0,"all_zero_FE_boundary","estimable_mean_cell"),"validation_rows")]
  keepcity<-trainstats$city[trainstats$n_positive>0]
  d[,city_fac:=factor(city,levels=sort(keepcity))]
  # Keep held-out rows in the wide object for honest boundary/unseen-city scores.
  tr<-d[train&city%in%keepcity]
  dropped<-data.table(field=character(),reason=character())
  if(!nrow(tr))return(list(data=tr,training=tab,status="no_estimable_city_sex",controls=controls,dropped=dropped))
  if(job$architecture=="independent") {
    constants<-controls[vapply(controls,function(f)uniqueN(tr[[f]])<2L,logical(1))]
    if(length(constants))dropped<-rbind(dropped,data.table(field=constants,reason="constant_in_training_city"))
    controls<-setdiff(controls,constants)
  }
  if(uniqueN(tr$z_road_mean)<job$k||uniqueN(tr$date_num)<5L)
    return(list(data=tr,training=tab,status="insufficient_L_or_date_basis_support",controls=controls,dropped=dropped))
  rank<-v2_rank(tr,controls,job$architecture,length(keepcity))
  if(rank$rank<rank$p&&job$architecture=="independent") {
    aliases<-intersect(rank$aliases,controls)
    if(length(aliases)) {
      dropped<-rbind(dropped,data.table(field=aliases,reason="exact_parametric_linear_dependence_fixed_order"))
      controls<-setdiff(controls,aliases);rank<-v2_rank(tr,controls,job$architecture,length(keepcity))
    }
  }
  list(data=tr,training=tab,status=if(rank$rank==rank$p)"ready"else"parametric_rank_deficient",
    controls=controls,dropped=dropped,rank=rank,city_levels=sort(keepcity))
}

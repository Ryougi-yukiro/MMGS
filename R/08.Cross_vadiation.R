# MMGS, GPL-3. PEI implementation revised 2027-01-01.
# Source: Ryougi-yukiro/MMGS @ faab5bcad5bfdf4291fbcda575fb6ef9fbf7da92.
# Load 08 before 09 when using source() outside the package.

#' @title Multi-environment genomic cross-validation
#'
#' @description
#' MMGP (Multi-environment Multi-Genomic Prediction) is a function
#' for genomic prediction that incorporates cross-validation and
#' cross-environment prediction. It utilizes both
#' genetic and environmental information to predict phenotypic values.
#' The function supports various genomic prediction methods and models,
#' allowing users to choose the most suitable approach
#' based on data characteristics and preferences.
#'
#' @param geno Matrix (n x m) of genotypes for the training population:
#'             n lines with m markers.PEI accepts -1/0/1 or 0/1/2 dosage.
#'             Missing markers are not allowed.
#' @param pheno Vector (n x j) of "phenotypes," i.e.,
#'              observations or pre-processed, corrected values.
#' @param env Data.frame (j x l) of "environmental information,"
#'           i.e., environmental conditions corresponding to phenotypes.
#' @param para Data.frame returned from envMeanPara function,
#'             providing information about environmental means and parameters.
#' @param Para_Name The most relevant environmental covariates to the subject's phenotype,
#'                  obtained after stepwise correlation calculations.
#' @param depend The options for genomic breeding within different environment.
#'               The available options are:
#'               1.Norm(Reaction Norm Model)
#'               2.PEI(Polygenic Environment Interaction Model)
#' @param fold Number of folds for cross-validation.
#'              Smallest recommended value is fold = 2.
#' @param reshuffle Number of independent replicates for cross-validation.
#'                  RM.E runs once.
#' @param methods A vector specifying the prediction methods to be used.
#' @param model The options for genomic breeding cross vadiation methods.
#' @param ENalpha Used for Elastic Net prediction model,
#'                with a value range from 0 to 1.
#' @param nIter Number of iterations for the Bayesian model.
#' @param burnIn Number of burn-in iterations for the Bayesian model.
#' @param thin Thinning parameter for the Bayesian model.
#' @param SVM_cost Cost of constraints violation for SVM (default: 10).
#' @param kernel the kernel used in training and predicting.
#'               You might consider changing some of the following parameters,
#'               depending on the kernel type.
#'               linear, polynomial, radial basis, sigmoid.
#' @param gamma Parameter needed for all kernels except linear (default: 0.001).
#' @param GBM_params A list of parameters for LightGBM.
#'                   See LightGBM documentation for details.
#' @param GBM_rounds Number of training rounds for LightGBM.
#' @param ms1 PEI excludes sites with at least ms1 missing lines when supplied.
#' @param ms2 Remove the line for which the number of missing environments > ms2.
#' @param Envs Assign variable column names of Envs. Default is Envs.
#' @param Obs Assign variable  names of Observed values. Default is Obs.
#' @param line_code Assign variable column names of line_code.Default is line_code.
#'
#' @param pei_structure PEI only. 'block' follows eq. 16; 'shared' uses common
#'   marker intercepts and slopes for prediction in unobserved environments.
#' @param searching_daps For PEI, pass daily weather as para and the search horizon
#'   to select a >=7 day window on training means. NULL uses a fixed index.
#' @param standardize_E Scale the interaction index on training sites only.
#' @param seed Optional reproducible PEI seed. The caller's RNG state is restored.
#' @details PEI uses line_code IDs, env_code keys, and 0/1/2 or -1/0/1 markers.
#'   For PEI rrBLUP and GBLUP use the same dual REML fit. rrBLUPJ and RRJ
#'   are aliases of rrBLUP and RR. See the accompanying guide for the API.
#'   RM.G holds out lines, RM.E sites, and RM.GE both axes.
#'   The fourth result contains all out-of-fold predictions, the fifth fit details.
#' @return The class MMGP returns a list containing:
#'         The Observed and Predicted Values of each line in Multiple Environments.
#'         The Predictive accuracy in Multiple Environments.Calculated by Pearson Cor.
#'         Pooled Pearson correlation across environments.
#'
#' @export
#' @importFrom stats cor lm dist
#' @importFrom dplyr %>% mutate group_by row_number select
#' @importFrom grDevices heat.colors

#' @examples
#' \donttest{
#' env_trait<-env_trait_calculate(data=trait,trait="FTgdd",env="env_code")
#' LbyE<-LbyE_calculate(data=trait,trait="FTgdd",env="env_code",line="line_code")
#' pheno<-LbyE[which(as.character(LbyE$line_code)%in%
#' c("line_code",as.character(geno$line_code))),]
#'
#' env_trait<-env_trait_calculate(trait,"FTgdd","env_code")
#' envMeanPara<-EPM(data=env_trait,env_paras=PTT_PTR)
#'
#' out<-MMGP(pheno=pheno,geno=geno,env=env_info,
#'          para=envMeanPara,Para_Name="PTT",model="rrBLUP",
#'          depend="PEI",fold=2,reshuffle=5,methods="RM.G",
#'          ms1=2,ms2=2)
#' }
MMGP<-function(pheno,geno,env,para,Para_Name,model,depend=NULL,
               fold=NULL,reshuffle=NULL,
               methods=NULL,ENalpha=NULL,SVM_cost=NULL,gamma=NULL,kernel=NULL,
               nIter=NULL,burnIn=NULL,thin=NULL,GBM_params=NULL,GBM_rounds=NULL,
               Envs=NULL,Obs=NULL,line_code=NULL,ms1=NULL,ms2=NULL,
               pei_structure="block", searching_daps=NULL,
               standardize_E=FALSE, seed=NULL){
  if(is.null(depend)){
    depend="Norm"
  }
  if(is.null(ENalpha)){
    ENalpha=0.5
  }
  if(is.null(methods)){
    methods="RM.G"
  }
  if(is.null(fold)){
    fold= 2
  }
  if(is.null(reshuffle)){
    reshuffle= 5
  }
  if(is.null(kernel)){
    kernel="radial"
  }
  if(is.null(Envs)){
    Envs=Envs
  }
  if(is.null(Obs)){
    Obs=Obs
  }
  if(is.null(line_code)){
    line_code=line_code
  }
  if(is.null(nIter)){nIter=5000}
  if(is.null(burnIn)){burnIn=1000}
  if(is.null(thin)){thin=3}
  if(is.null(SVM_cost)){SVM_cost=10}
  if(is.null(gamma)){gamma=0.001}
  if(is.null(GBM_rounds)){GBM_rounds=100L}
  if (!depend %in% c("Norm", "PEI")) stop("Unknown depend")
  if (depend == "PEI") {
    if (!exists(".pei_prepare", mode = "function"))
      stop("Source R/08.Cross_vadiation.R before using PEI")
    if (!is.null(seed)) {
      had <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
      if (had) previous <- get(".Random.seed", .GlobalEnv)
      on.exit(if (had) assign(".Random.seed", previous, .GlobalEnv)
              else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE))
                rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
      set.seed(.pei_count(seed, "seed", 0L))
    }
    opt <- .pei_options(model, pei_structure, standardize_E, methods, ENalpha,
                        SVM_cost, gamma, kernel, nIter, burnIn, thin, GBM_params, GBM_rounds)
    d <- .pei_prepare(pheno, geno, env, para, Para_Name, line_code,
                      searching_daps, ms1, ms2)
    return(.pei_cv(d, opt, methods, fold, reshuffle))
  }
  if (is.null(ms2)) ms2 <- ncol(pheno) - 4
  if (is.null(ms1)) ms1 <- nrow(pheno) * 0.5
  removeSaveAt <- function(saveAt) {
    Sys.sleep(2)
    files <- list.files('.', paste0("^", saveAt,
                                    '.*(lambda|mu|varE|varB|varU|ScaleBayesA|
                                    parBayesB|parBayesC)\\.dat$'))
    tryCatch({
      invisible(lapply(files, file.remove))
    }, error = function(e) {

    })
  }

  enp=which(colnames(para) == Para_Name);
  para.name=colnames(pheno)[-1];

  para=para[para$env_code%in%para.name,];
  env=env[env$env_code%in%para.name,];
  order=match(para$env_code,env$env_code);
  env=env[order,];
  rm.env=colnames(pheno)[colSums(is.na(pheno))>=ms1];

  pheno=pheno[,which(!(colnames(pheno)%in%rm.env))];
  env=env[which(!(env$env_code%in%rm.env)),];
  para=para[which(!(para$env_code%in%rm.env)),];

  pheno.1=pheno
  keep=dim(pheno.1)[2]-rowSums(is.na(pheno.1))
  pheno=pheno.1[which(keep>=ms2),];
  n.line=dim(pheno)[1];
  n.para=dim(pheno)[2]-1;

  coloo=heat.colors(n.para);
  if(depend == "Norm"){
    if(methods=="RM.E"){
      pheno.hat=matrix(999,n.line,dim(para)[1]);
      cor.whole=numeric();
      for(k in 1:n.para){
        for(j in 1:n.line){
          x1=para[,enp][-k];
          y1=as.vector(t(pheno[j,-c(1,1+k)]));
          coe=lm(y~x,data=data.frame(x=x1,y=y1));
          y.hat=summary(coe)$coefficients[1,1]+summary(coe)$coefficients[2,1]*para[,enp][k];
          pheno.hat[j,k]=y.hat;
        }
        cor.each=cor(as.numeric(pheno.hat[,k]),as.numeric(pheno[,k+1]),
                     use = "complete.obs");
        cor.whole=c(as.numeric(cor.whole),as.numeric(cor.each));
      }
      observe=as.vector(as.matrix(pheno[,-1]));
      predict=as.vector(pheno.hat);

      r_within=cor.whole;y1
      names(r_within)=colnames(pheno)[-1];
      r_within=data.frame(cor_within=r_within,para=colnames(pheno)[-1]);
      r_across=cor(as.numeric(observe),as.numeric(predict),use = "complete.obs");
      outforfigure=data.frame(obs=observe,pre=predict,
                              col=rep(coloo,times=rep(n.line,n.para)),
                              para=rep(colnames(pheno)[-1],
                                       times=rep(n.line,n.para)))
      return(list(outforfigure,r_within,r_across));
    }
    if(methods=="RM.G"){
      intercept=numeric();
      slope=numeric();
      for(j in 1:n.line)
      {
        x1=para[,enp];
        y1=as.vector(t(pheno[j,-c(1)]));

        coe=lm(y~x,data=data.frame(x=x1,y=y1));
        inter=summary(coe)$coefficients[1,1]
        slop=summary(coe)$coefficients[2,1];
        intercept=c(intercept,inter);
        slope=c(slope,slop);
      }
      genotype.match=match(pheno[,1],geno[,1])
      genotype_1=geno[genotype.match,];
      genotype.impute=rrBLUP::A.mat(genotype_1[,-1],max.missing=0.5,
                                    impute.method="mean",return.imputed=T);
      SFI=cbind(genotype_1[,1],genotype.impute$imputed);
      genotype=matrix(suppressWarnings(as.numeric(unlist(SFI))),nrow=nrow(SFI))
      Marker=genotype[,-1];
      intercept.hat=numeric();
      slope.hat=numeric();
      cor.within=matrix(999,reshuffle,n.para);
      cor.all=numeric();
      for(i in 1:reshuffle){
        cross = sample(rep(1:fold,each=ceiling(n.line/fold)),n.line)
        yhat.whole.cross=numeric();yobs.whole.cross=numeric();
        for(f in 1:fold){
          id.T=c(1:n.line)[cross!=f]; id.V=c(1:n.line)[cross==f];
          if(model == "rrBLUP"){
            y0=intercept;
            ans<-rrBLUP::mixed.solve(y=y0[id.T],Z=genotype[id.T,-1])
            e=as.matrix(ans$u)
            G.pred=Marker[id.V,]
            y_pred=as.matrix(G.pred) %*% e
            GEBV.inter=c(y_pred[,1])+c(ans$beta);
            y0=slope;
            ans<-rrBLUP::mixed.solve(y=y0[id.T],Z=genotype[id.T,-1])
            e=as.matrix(ans$u)
            G.pred=Marker[id.V,]
            y_pred=as.matrix(G.pred) %*% e
            GEBV.slope=c(y_pred[,1])+c(ans$beta);
          }else if(model == "LASSO"){
            y0<-intercept
            cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                      alpha=1)
            lambda_min <- cv.fit$lambda.min
            G.pred<-Marker[id.V,]
            GEBV.inter<- stats::predict(cv.fit,newx=G.pred,s=c(lambda_min))
            y0<-slope
            cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                      alpha=1)
            lambda_min <- cv.fit$lambda.min
            G.pred<-Marker[id.V,]
            GEBV.slope<- stats::predict(cv.fit,newx=G.pred,s=c(lambda_min))

          }else if(model == "RR"){
            y0<-intercept;
            cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                      alpha=0)
            lambda_min <- cv.fit$lambda.min
            G.pred<-Marker[id.V,]
            GEBV.inter<- stats::predict(cv.fit,newx=G.pred,s=c(lambda_min))

            y0<-slope;
            cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                      alpha=0)
            lambda_min <- cv.fit$lambda.min
            G.pred<-Marker[id.V,]
            GEBV.slope<- stats::predict(cv.fit,newx=G.pred,s=c(lambda_min))

          }
          else if(model == "EN"){
            y0<-intercept
            cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                      alpha=ENalpha)
            lambda_min <- cv.fit$lambda.min
            G.pred<-Marker[id.V,]
            GEBV.inter<- stats::predict(cv.fit,newx=G.pred,s=c(lambda_min))

            y0<-slope
            cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                      alpha=ENalpha)
            lambda_min <- cv.fit$lambda.min
            G.pred<-Marker[id.V,]
            GEBV.slope<- stats::predict(cv.fit,newx=G.pred,s=c(lambda_min))

          } else if(model == "RF"){
            y0=intercept;
            GEBV.inter<-randomForest::randomForest(genotype[id.T,-1], y=y0[id.T],
                                                   xtest=Marker[id.V,])$test$predicted

            y0=slope;
            GEBV.slope<-randomForest::randomForest(genotype[id.T,-1], y=y0[id.T],
                                                   xtest=Marker[id.V,])$test$predicted
          }
          else if(model == "SVM"){
            y0=intercept;
            model.inter<-e1071::svm(genotype[id.T,-1], y=y0[id.T],method="nu-regression",
                                    kernel=kernel,cost=SVM_cost,gamma=gamma,max_iter=10)
            GEBV.inter<-stats::predict(model.inter,Marker[id.V,])

            y0=slope;
            model.slope<-e1071::svm(genotype[id.T,-1], y=y0[id.T]*10000,method="nu-regression",
                                    kernel=kernel,cost=SVM_cost,gamma=gamma,max_iter=10)
            GEBV.slope<-stats::predict(model.slope,Marker[id.V,])/10000
          }
          else if(model == "BA" | model == "BC" | model == "BL" | model == "BRR"
                  | model == "BB" ){
            y0=intercept;
            GENO = genotype[,-1]
            y0[id.V]<-NA
            yNa<-y0
            saveAt = stringi::stri_rand_strings(1, 32, '[a-zA-Z]');
            S0=NULL;weights=NULL;R2=0.5;
            if(model =="BA"){
              nIter=nIter;burnIn=burnIn;thin=thin;
              ETA<-list(list(X=GENO,model='BayesA'))}
            else if (model =="BB"){
              nIter=nIter;burnIn=burnIn;thin=thin;
              ETA<-list(list(X=GENO,model='BayesB'))}
            else if (model =="BC"){
              nIter=nIter;burnIn=burnIn;thin=thin;
              ETA<-list(list(X=GENO,model='BayesC'))}
            else if (model =="BL"){
              nIter=nIter;burnIn=burnIn;thin=thin;
              ETA<-list(list(X=GENO,model='BL'))}
            else if (model =="BRR"){
              nIter=nIter;burnIn=burnIn;thin=thin;
              ETA<-list(list(X=GENO,model='BRR'))}
            model.inter=BGLR::BGLR(y=yNa,ETA=ETA,nIter=nIter,
                                   burnIn=burnIn,thin=thin,
                                   saveAt=saveAt,df0=5,S0=S0,
                                   weights=weights,R2=R2,verbose=F)
            GEBV.inter<-model.inter$yHat[id.V]
            removeSaveAt(saveAt)

            y0=slope;
            GENO = genotype[,-1]
            y0[id.V]<-NA
            yNa<-y0
            saveAt = stringi::stri_rand_strings(1, 32, '[a-zA-Z]');
            S0=NULL;weights=NULL;R2=0.5;
            if(model =="BA"){
              nIter=nIter;burnIn=burnIn;thin=thin;
              ETA<-list(list(X=GENO,model='BayesA'))}
            else if (model =="BB"){
              nIter=nIter;burnIn=burnIn;thin=thin;
              ETA<-list(list(X=GENO,model='BayesB'))}
            else if (model =="BC"){
              nIter=nIter;burnIn=burnIn;thin=thin;
              ETA<-list(list(X=GENO,model='BayesC'))}
            else if (model =="BL"){
              nIter=nIter;burnIn=burnIn;thin=thin;
              ETA<-list(list(X=GENO,model='BL'))}
            else if (model =="BRR"){
              nIter=nIter;burnIn=burnIn;thin=thin;
              ETA<-list(list(X=GENO,model='BRR'))}
            model.slope=BGLR::BGLR(y=yNa,ETA=ETA,nIter=nIter,
                                   burnIn=burnIn,thin=thin,
                                   saveAt=saveAt,df0=5,S0=S0,
                                   weights=weights,R2=R2,verbose=F)
            GEBV.slope<-model.slope$yHat[id.V]
            removeSaveAt(saveAt)
          }
          else if(model =="GBLUP"){
            y0<-intercept
            y0[id.V]<-NA
            yNa<-y0
            GENO<-as.data.frame(geno[,-1])
            rownames(GENO)<-geno[,1]
            A <- rrBLUP::A.mat(as.data.frame(GENO))
            dataF <- data.frame(genoID = rownames(GENO), intcp = y0)
            #A<-rrBLUP::A.mat(as.data.frame(geno[id.V,-1]))
            #dataF=data.frame(genoID=rownames(geno[id.V,-1]),intcp=y0[id.V])
            MODEL<-rrBLUP::kin.blup(data=dataF,geno="genoID",
                                    pheno="intcp", GAUSS=FALSE, K=A,
                                   PEV=TRUE,n.core=1,theta.seq=NULL)
            GEBV.inter<-MODEL$pred[id.V]
            #GEBV.inter<-MODEL$pred
            #print("OK")


            y0<-slope
            y0[id.V]<-NA
            yNa<-y0
            GENO<-as.data.frame(geno[,-1])
            rownames(GENO)<-geno[,1]
            A <- rrBLUP::A.mat(as.data.frame(GENO))
            rownames(A)<-geno[,1]
            dataF <- data.frame(genoID = rownames(GENO), intcp = y0)
            #A<-rrBLUP::A.mat(as.data.frame(geno[id.V,-1]))
            #dataF=data.frame(genoID=rownames(geno[id.V,-1]),intcp=y0[id.V])
            MODEL<-rrBLUP::kin.blup(data=dataF,geno="genoID",
                                    pheno="intcp", GAUSS=FALSE, K=A,
                                    PEV=TRUE,n.core=1,theta.seq=NULL)
            GEBV.slope<-MODEL$pred[id.V]
            #GEBV.slope<-MODEL$pred

          }
          else if(model =="RKHS" | model =="MKRKHS"){
            y0=intercept;
            GENO = genotype[,-1]
            y0[id.V]<-NA
            yNa<-y0

            X = GENO
            p = ncol(X)

            X <- scale(X,center=TRUE,scale=TRUE)
            D <- (as.matrix(dist(X,method='euclidean'))^2)/p
            h <- 0.5
            K=exp(-h*D)
            saveAt=stringi::stri_rand_strings(1, 32, '[a-zA-Z]');
            if(model =="RKHS"){
              ETA= list(list(K=K, model='RKHS'))
              MODEL <- BGLR::BGLR(y=yNa,ETA=ETA,nIter=nIter,
                                  burnIn=burnIn, saveAt = saveAt,verbose=F)}
            else if(model =="MKRKHS"){
              h <- sqrt(c(0.2,0.5,0.8))
              #3# Kernel Averaging using BGLR
              ETA <- list(list(K=exp(-h[1]*D),model='RKHS'),
                          list(K=exp(-h[2]*D),model='RKHS'),
                          list(K=exp(-h[3]*D),model='RKHS'))
              MODEL <- BGLR::BGLR(y=yNa,ETA=ETA,nIter=nIter,
                                  burnIn=burnIn, saveAt = saveAt,verbose=F)
            }
            GEBV.inter<-MODEL$yHat[id.V]
            removeSaveAt(saveAt)
            y0=slope;
            GENO = genotype[,-1]
            y0[id.V]<-NA
            yNa<-y0

            X = GENO
            p = ncol(X)

            X <- scale(X,center=TRUE,scale=TRUE)
            D <- (as.matrix(dist(X,method='euclidean'))^2)/p
            h <- 0.5
            K=exp(-h*D)
            saveAt=stringi::stri_rand_strings(1, 32, '[a-zA-Z]');

            if(model =="RKHS"){
              ETA= list(list(K=K, model='RKHS'))
              MODEL <- BGLR::BGLR(y=yNa,ETA=ETA,nIter=nIter,
                                  burnIn=burnIn, saveAt = saveAt,verbose=F)
            }
            else if(model =="MKRKHS"){
              h <- sqrt(c(0.2,0.5,0.8))
              #3# Kernel Averaging using BGLR
              ETA <- list(list(K=exp(-h[1]*D),model='RKHS'),
                          list(K=exp(-h[2]*D),model='RKHS'),
                          list(K=exp(-h[3]*D),model='RKHS'))
              MODEL <- BGLR::BGLR(y=yNa,ETA=ETA,nIter=nIter,
                                  burnIn=burnIn, saveAt = saveAt,verbose=F)
            }
            GEBV.slope<-MODEL$yHat[id.V]
            #return(list(GEBV.inter,GEBV.slope))
            removeSaveAt(saveAt)
          }
          if(model == "GBM"){
            if(is.null(GBM_params)){
              params <- list(boosting="gbdt",objective = "regression",
                             metric = "RMSE",min_data = 1L,
                             learning_rate = 0.001,num_iterations=1000,
                             num_leaves=3,max_depth=-1,
                             early_stopping_round=50L,cat_l2=10,
                             skip_drop=0.5,drop_rate=0.5,
                             cat_smooth=5)
            }
            #print(params)
            y0=intercept;
            dtrain <- lightgbm::lgb.Dataset(genotype[id.T,-1], label = y0[id.T])
            dtest <- lightgbm::lgb.Dataset.create.valid(dtrain,
                                                        genotype[id.V,-1],
                                                        label = y0[id.V])
            valids <- list(test = dtest)
            model.inter <- lightgbm::lgb.train(params = params,data = dtrain
                                               ,valids = valids,
                                               nrounds = GBM_rounds,
                                               verbose = -1)
            GEBV.inter <- stats::predict(model.inter, Marker[id.V,])

            y0=slope;
            dtrain <- lightgbm::lgb.Dataset(genotype[id.T,-1], label = y0[id.T])
            dtest <- lightgbm::lgb.Dataset.create.valid(dtrain,
                                                        genotype[id.V,-1],
                                                        label = y0[id.V])
            valids <- list(test = dtest)
            model.slope <- lightgbm::lgb.train(params = params,data = dtrain,
                                               valids = valids,
                                               nrounds = GBM_rounds,
                                               verbose = -1)
            GEBV.slope <- stats::predict(model.slope, Marker[id.V,])
            #rm(ls(model.slope,model.slope))
            #return(model.inter)
          }
          yhat.para=matrix(999,length(id.V),n.para);
          yobs.para=matrix(999,length(id.V),n.para);

          for(j in 1:n.para)
          {
            yhat=GEBV.inter+GEBV.slope*para[j,enp];
            yobs=pheno[id.V,j+1];
            #return(list(yhat,yhat.para[,1]))
            yhat.para[,j]=yhat;yobs.para[,j]=yobs;
          }
          yhat.whole.cross=rbind(yhat.whole.cross,yhat.para);
          yobs.whole.cross=rbind(yobs.whole.cross,yobs.para);
        }
        for(j in 1:n.para)
        {cor.within[i,j]=cor(yhat.whole.cross[,j],
                             yobs.whole.cross[,j],
                             use = "complete.obs");}

        cor.all=c(cor.all,cor(as.vector(yhat.whole.cross),
                              as.vector(yobs.whole.cross),
                              use = "complete.obs"));
      }
      #Correlation within environment 50 times
      r_within=apply(cor.within,2,mean);names(r_within)=colnames(pheno)[-1];
      r_within=data.frame(cor_within=r_within,para=colnames(pheno)[-1]);
      #Correlation across environment 50 times
      r_across=mean(cor.all);
      #Observation and prediction last time
      outforfigure=data.frame(obs=as.vector(yobs.whole.cross),
                              pre=as.vector(yhat.whole.cross),
                              col=rep(coloo,times=rep(n.line,n.para)),
                              para=rep(colnames(pheno)[-1],
                                       times=rep(n.line,n.para)))
      colnames(cor.within)=colnames(pheno)[-1];
      r_within=cor.within;
      r_across=cor.all;
      return(list(outforfigure,r_within,r_across));
    }
    if(methods=="RM.GE"){
      genotype.match=match(pheno[,1],geno[,1])
      genotype_1=geno[genotype.match,];
      genotype.impute=rrBLUP::A.mat(genotype_1[,-1],max.missing=0.5,
                                    impute.method="mean",return.imputed=T);
      SFI=cbind(genotype_1[,1],genotype.impute$imputed);
      genotype=matrix(suppressWarnings(as.numeric(SFI)),nrow=nrow(SFI))
      Marker=genotype[,-1];

      cor.within=matrix(999,reshuffle,n.para);cor.all=numeric();
      for(i in 1:reshuffle)
      {
        obs_matrix=matrix(999,n.line,n.para);pre_matrix=matrix(999,n.line,n.para);
        for(k in 1:n.para)
        {
          intercept=numeric();
          slope=numeric();
          for(j in 1:n.line)
          {
            x1=para[-k,enp];
            y1=as.vector(t(pheno[j,-c(1,1+k)]));

            coe=lm(y~x,data=data.frame(x=x1,y=y1));
            inter=summary(coe)$coefficients[1,1]
            slop=summary(coe)$coefficients[2,1];
            intercept=c(intercept,inter);
            slope=c(slope,slop);
          }

          cross = sample(rep(1:fold,each=ceiling(n.line/fold)),n.line)
          yhat.whole=numeric();
          yobs.whole=numeric();

          for(f in 1:fold)
          {
            id.T=c(1:n.line)[cross!=f]; id.V=c(1:n.line)[cross==f];

            if(model == "rrBLUP"){
              y0=intercept;
              ans<-rrBLUP::mixed.solve(y=y0[id.T],Z=genotype[id.T,-1])
              e=as.matrix(ans$u)
              G.pred=Marker[id.V,]
              y_pred=as.matrix(G.pred) %*% e
              GEBV.inter=c(y_pred[,1])+c(ans$beta);

              y0=slope;
              ans<-rrBLUP::mixed.solve(y=y0[id.T],Z=genotype[id.T,-1])
              e=as.matrix(ans$u)
              G.pred=Marker[id.V,]
              y_pred=as.matrix(G.pred) %*% e
              GEBV.slope=c(y_pred[,1])+c(ans$beta);

            }
            else if (model == "LASSO"){
              y0=intercept;
              cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                        family="gaussian",alpha=1)
              lambda_min <- cv.fit$lambda.min
              coef<-coef(cv.fit)
              e=as.matrix(coef@x[-1])
              G.pred=Marker[id.V,]
              selected_features <- which(as.vector(coef(cv.fit)[-1, ]) != 0)

              G.pred_LASSO <- G.pred[, selected_features]
              y_pred=as.matrix(G.pred_LASSO) %*% e
              GEBV.inter=c(y_pred[,1])+c(coef@x[1]);

              y0=slope;
              cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                        family="gaussian",alpha=1)
              lambda_min <- cv.fit$lambda.min
              coef<-coef(cv.fit)
              e=as.matrix(coef@x[-1])
              G.pred=Marker[id.V,]
              selected_features <- which(as.vector(coef(cv.fit)[-1, ]) != 0)

              G.pred_LASSO <- G.pred[, selected_features]
              y_pred=as.matrix(G.pred_LASSO) %*% e
              GEBV.slope=c(y_pred[,1])+c(coef@x[1]);
            }
            else if (model == "RR"){
              y0=intercept;
              cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                        alpha=0)
              lambda_min <- cv.fit$lambda.min
              coef<-coef(cv.fit)
              e=as.matrix(coef@x[-1])
              G.pred=Marker[id.V,]
              selected_features <- which(as.vector(coef(cv.fit)[-1, ]) != 0)

              G.pred_LASSO <- G.pred[, selected_features]
              y_pred=as.matrix(G.pred_LASSO) %*% e
              GEBV.inter=c(y_pred[,1])+c(coef@x[1]);

              y0=slope;
              cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                        alpha=0)
              lambda_min <- cv.fit$lambda.min
              coef<-coef(cv.fit)
              e=as.matrix(coef@x[-1])
              G.pred=Marker[id.V,]
              selected_features <- which(as.vector(coef(cv.fit)[-1, ]) != 0)

              G.pred_LASSO <- G.pred[, selected_features]
              y_pred=as.matrix(G.pred_LASSO) %*% e
              GEBV.slope=c(y_pred[,1])+c(coef@x[1]);
            }
            else if (model == "EN"){
              y0=intercept;
              cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                        family="gaussian",alpha=ENalpha)
              lambda_min <- cv.fit$lambda.min
              coef<-coef(cv.fit)
              e=as.matrix(coef@x[-1])
              G.pred=Marker[id.V,]
              selected_features <- which(as.vector(coef(cv.fit)[-1, ]) != 0)

              G.pred_EN <- G.pred[, selected_features]
              y_pred=as.matrix(G.pred_EN) %*% e
              GEBV.inter=c(y_pred[,1])+c(coef@x[1]);

              y0=slope;
              cv.fit<-glmnet::cv.glmnet(y=y0[id.T],x=genotype[id.T,-1],
                                        family="gaussian",alpha=ENalpha)
              lambda_min <- cv.fit$lambda.min
              coef<-coef(cv.fit)
              e=as.matrix(coef@x[-1])
              G.pred=Marker[id.V,]
              selected_features <- which(as.vector(coef(cv.fit)[-1, ]) != 0)

              G.pred_EN <- G.pred[, selected_features]
              y_pred=as.matrix(G.pred_EN) %*% e
              GEBV.slope=c(y_pred[,1])+c(coef@x[1]);
            }
            else if (model == "SVM"){
              y0=intercept;
              model.inter<-e1071::svm(genotype[id.T,-1], y=y0[id.T],
                                      method="nu-regression",
                                      kernel=kernel,cost=SVM_cost,gamma=gamma)
              GEBV.inter<-stats::predict(model.inter,Marker[id.V,])

              y0=slope;
              model.slope<-e1071::svm(genotype[id.T,-1], y=y0[id.T],
                                      method="nu-regression",
                                      kernel=kernel,cost=SVM_cost,
                                      gamma=gamma)
              GEBV.slope<-stats::predict(model.slope,Marker[id.V,])
            }
            else if (model == "RF"){
              y0=intercept;
              GEBV.inter<-randomForest::randomForest(genotype[id.T,-1],
                                                     y=y0[id.T],
                                                     xtest=Marker[id.V,])$test$predicted

              y0=slope;
              GEBV.slope<-randomForest::randomForest(genotype[id.T,-1],
                                                     y=y0[id.T],
                                                     xtest=Marker[id.V,])$test$predicted
            }
            else if(model =="GBLUP"){
              y0=intercept;
              A<-rrBLUP::A.mat(geno[id.V,-1])
              dataF=data.frame(genoID=rownames(geno[id.V,-1]),intcp=y0[id.V])
              MODEL=rrBLUP::kin.blup(data=dataF,geno="genoID",pheno="intcp",
                                     GAUSS=FALSE, K=A,
                                     PEV=TRUE,n.core=1,theta.seq=NULL)
              GEBV.inter<-MODEL$pred


              y0=slope;
              A<-rrBLUP::A.mat(geno[id.V,-1])

              dataF=data.frame(genoID=rownames(geno[id.V,-1]),slope=y0[id.V])
              MODEL=rrBLUP::kin.blup(data=dataF,geno="genoID",pheno="slope",
                                     GAUSS=FALSE, K=A,
                                     PEV=TRUE,n.core=1,theta.seq=NULL)
              GEBV.slope<-MODEL$pred
            }
            ###All the predicted slope and intercept
            yhat=GEBV.inter+GEBV.slope*para[k,enp];
            yobs=pheno[id.V,k+1];


            yhat.whole=c(yhat.whole,yhat);
            yobs.whole=c(yobs.whole,yobs);
          }
          cor.within[i,k]=cor(yhat.whole,yobs.whole,use = "complete.obs");
          obs_matrix[,k]=yobs.whole;
          pre_matrix[,k]=yhat.whole;
        }
        cor.shuffle=cor(as.vector(obs_matrix),as.vector(pre_matrix),
                        use = "complete.obs")
        cor.all=c(cor.all,cor.shuffle);
      }
      yhat.whole.cross=pre_matrix;
      yobs.whole.cross=obs_matrix;
      r_within=apply(cor.within,2,mean);names(r_within)=colnames(pheno)[-1];
      r_across=mean(cor.all);
      outforfigure=data.frame(obs=as.vector(yobs.whole.cross),
                              pre=as.vector(yhat.whole.cross),
                              col=rep(coloo,times=rep(n.line,n.para)),
                              para=rep(colnames(pheno)[-1],
                                       times=rep(n.line,n.para)))
      colnames(cor.within)=colnames(pheno)[-1];
      r_within=cor.within;
      r_across=cor.all;
      return(list(outforfigure,r_within,r_across));
    }
  }
}

# Common PEI code for MMGP and MMPrdM. All cell indices are column-major:
# line varies fastest, environment slowest (eq. 6). No phenotype is imputed.
.pei_count <- function(x, name, lower = 1L) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x) ||
      x < lower || x > .Machine$integer.max || x != floor(x))
    stop(name, " must be an integer >= ", lower)
  as.integer(x)
}

.pei_key <- function(x, label) {
  x <- as.character(x)
  if (!length(x) || anyNA(x) || any(!nzchar(trimws(x))) || anyDuplicated(x))
    stop(label, " must contain unique, nonempty IDs")
  x
}

.pei_numeric <- function(x, label) {
  if (is.factor(x)) x <- as.character(x)
  z <- suppressWarnings(as.numeric(x))
  if (any(is.na(z) & !is.na(x)) || any(is.infinite(z)))
    stop(label, " contains nonnumeric or infinite values")
  z
}

.pei_matrix <- function(x, id, label) {
  if (is.matrix(x) && !id %in% colnames(x) && !is.null(rownames(x)) &&
      !is.null(colnames(x))) {
    ids <- rownames(x)
    x <- as.data.frame(x, optional = TRUE, stringsAsFactors = FALSE)
    x[[id]] <- ids
  }
  x <- as.data.frame(x, stringsAsFactors = FALSE, optional = TRUE)
  if (!id %in% names(x) || ncol(x) < 2 || !nrow(x))
    stop(label, " needs an ID column named ", id, " and data columns")
  ids <- .pei_key(x[[id]], label)
  .pei_key(names(x), paste(label, "columns"))
  x[[id]] <- NULL
  z <- do.call(cbind, lapply(x, .pei_numeric, label = label))
  dimnames(z) <- list(ids, names(x))
  z
}

# Precompute weather summaries only. The winning window is chosen again for
# every training mask. Use row order within site if Date is unavailable.
.pei_weather <- function(para, sites, variables, days) {
  if (!length(variables) || !all(variables %in% names(para)) ||
      any(variables %in% c("mean", "q25", "q75", "n_obs", "env_code", "Date")))
    stop("Supply environmental covariates in Para_Name, never phenotype summaries")
  if (is.null(days)) {
    if (length(variables) != 1L) stop("Specify one fixed index or use searching_daps")
    k <- match(sites, .pei_key(para$env_code, "para$env_code"))
    v <- .pei_numeric(para[[variables]][k], "environmental index")
    if (anyNA(v)) stop("Missing environment or environmental index")
    return(list(values = matrix(v, ncol = 1L),
                info = data.frame(variable = variables, start = NA_integer_, end = NA_integer_)))
  }
  days <- .pei_count(days, "searching_daps", 7L)
  by_site <- lapply(sites, function(s) {
    a <- para[which(para$env_code == s), , drop = FALSE]
    if (nrow(a) < days) stop("Insufficient daily weather for ", s)
    if ("Date" %in% names(a)) {
      .pei_key(a$Date, paste("Date in", s))
      a <- a[order(a$Date), , drop = FALSE]
    }
    a[seq_len(days), , drop = FALSE]
  })
  first <- rep(seq_len(days - 6L), times = (days - 6L):1)
  last <- unlist(lapply(seq_len(days - 6L), function(i) (i + 6L):days))
  values <- lapply(variables, function(v) {
    t(matrix(vapply(by_site, function(a) {
      z <- .pei_numeric(a[[v]], v)
      if (anyNA(z)) stop("Incomplete daily weather for ", v)
      cs <- c(0, cumsum(z))
      (cs[last + 1L] - cs[first]) / (last - first + 1L)
    }, numeric(length(first))), nrow = length(first)))
  })
  list(values = do.call(cbind, values),
       info = data.frame(variable = rep(variables, each = length(first)),
                         start = first, end = last))
}

.pei_prepare <- function(pheno, geno, env, para, Para_Name, line_code,
                         searching_daps, ms1 = NULL, ms2 = NULL) {
  id <- if (is.null(line_code)) "line_code" else line_code
  Y <- .pei_matrix(pheno, id, "pheno")
  M <- .pei_matrix(geno, id, "geno")
  if (!is.null(ms1)) {
    # Preserve the historical >= ms1 environment exclusion threshold.
    Y <- Y[, colSums(is.na(Y)) < .pei_count(ms1, "ms1"), drop = FALSE]
  }
  if (!is.null(ms2))
    Y <- Y[rowSums(is.na(Y)) <= .pei_count(ms2, "ms2", 0L), , drop = FALSE]
  if (!nrow(Y) || !ncol(Y)) stop("No lines or environments remain")
  sites <- colnames(Y)
  if (!all(sites %in% .pei_key(env$env_code, "env$env_code")))
    stop("env must include all phenotype environments")
  k <- match(rownames(Y), rownames(M))
  if (anyNA(k)) stop("Missing genotype for ", rownames(Y)[which(is.na(k))[1]])
  M <- M[k, , drop = FALSE]
  if (anyNA(M)) stop("Missing marker dosage. Impute markers before fitting")
  if (any(M < 0) && all(M %in% c(-1, 0, 1))) M <- M + 1
  if (any(M < 0 | M > 2)) stop("Expected -1/0/1 or 0/1/2 additive dosage")
  if (is.null(para$env_code)) stop("para needs env_code")
  weather <- .pei_weather(para, sites, Para_Name, searching_daps)
  list(Y = Y, M = M, G = tcrossprod(M) / ncol(M), weather = weather,
       id = id, row = as.vector(row(Y)), col = as.vector(col(Y)))
}

.pei_index <- function(d, train, standardize) {
  y <- d$Y
  y[!train] <- NA_real_
  means <- colMeans(y, na.rm = TRUE)
  active <- is.finite(means)
  w <- d$weather
  j <- 1L
  r2 <- NA_real_
  if (!is.na(w$info$start[1])) {
    if (sum(active) < 3L || stats::sd(means[active]) == 0)
      stop("Window selection needs >=3 training environments with varying means")
    r <- suppressWarnings(stats::cor(means[active], w$values[active, , drop = FALSE]))
    if (!any(is.finite(r))) stop("No variable weather window in training data")
    j <- which.max(r^2)
    r2 <- r[j]^2
  }
  e <- w$values[, j]
  center <- mean(e[active])
  spread <- stats::sd(e[active])
  if (!is.finite(spread) || spread == 0) {
    if (standardize || any(!active))
      stop("Environmental slope cannot be estimated from constant training indices")
    z <- rep(0, length(e))
  } else z <- (e - center) / spread
  list(E = if (standardize) z else e, z = z,
       info = data.frame(w$info[j, , drop = FALSE], R2 = r2,
                         center = center, spread = spread, standardized = standardize))
}

# Rotate y and fixed effects to the eigenspace of the training kernel.
# Balanced trials need only two small decompositions. For incomplete blocks
# the per-site eigensystems also avoid a large dense marker design.
.pei_rotate <- function(d, tr, H, A, block) {
  i <- d$row[tr]
  j <- d$col[tr]
  I <- sort(unique(i))
  J <- sort(unique(j))
  if (length(tr) == length(I) * length(J)) {
    g <- eigen(d$G[I, I, drop = FALSE], symmetric = TRUE)
    h <- eigen(H[J, J, drop = FALSE], symmetric = TRUE)
    U <- g$vectors
    V <- h$vectors
    rotate <- function(x) as.vector(crossprod(U, matrix(x, length(I))) %*% V)
    back <- function(x) as.vector(U %*% matrix(x, length(I)) %*% t(V))
    return(list(A = vapply(seq_len(ncol(A)), function(k) rotate(A[, k]),
                           numeric(nrow(A))),
                L = as.vector(outer(g$values, h$values)), back = back))
  }
  groups <- if (block) split(seq_along(tr), j) else list(seq_along(tr))
  eig <- lapply(groups, function(s) {
    K <- d$G[i[s], i[s], drop = FALSE] * H[j[s], j[s], drop = FALSE]
    eigen(K, symmetric = TRUE)
  })
  L <- numeric(length(tr))
  for (k in seq_along(groups)) {
    s <- groups[[k]]
    L[s] <- eig[[k]]$values
    A[s, ] <- crossprod(eig[[k]]$vectors, A[s, , drop = FALSE])
  }
  back <- function(x) {
    for (k in seq_along(groups)) {
      s <- groups[[k]]
      x[s] <- eig[[k]]$vectors %*% x[s]
    }
    x
  }
  list(A = A, L = L, back = back)
}

# Profile restricted likelihood with one iid marker variance and one error
# variance. Scaling the entire kernel only changes the variance units.
.pei_blup <- function(d, tr, te, X, H, block) {
  a <- .pei_rotate(d, tr, H, cbind(d$Y[tr], X[tr, , drop = FALSE]), block)
  L <- pmax(a$L, 0)
  df <- length(tr) - ncol(X)
  if (df <= 0L || max(L) == 0) stop("Insufficient information to fit PEI")
  y <- a$A[, 1L]
  x <- a$A[, -1L, drop = FALSE]
  profile <- function(log_ratio, fit = FALSE) {
    v <- L + exp(log_ratio)
    R <- chol(crossprod(x, x / v))
    b <- backsolve(R, forwardsolve(t(R), crossprod(x, y / v)))
    u <- y - drop(x %*% b)
    if (fit) return(list(beta = b, alpha = a$back(u / v)))
    sum(log(v)) + 2 * sum(log(diag(R))) +
      df * log(max(sum(u^2 / v) / df, .Machine$double.xmin))
  }
  bounds <- log(mean(L)) + c(-18, 18)
  sol <- stats::optimize(profile, bounds, tol = 1e-7)
  fit <- profile(sol$minimum, TRUE)
  W <- matrix(0, nrow(d$Y), ncol(d$Y))
  W[tr] <- fit$alpha
  genetic <- d$G %*% W %*% H
  list(pred = drop(X[te, , drop = FALSE] %*% fit$beta) + genetic[te],
       lambda = exp(sol$minimum))
}

# Explicit design for estimators requiring predictors. Within an environment
# each row has the 2p entries [M_i, E_j M_i] (eqs. 14-15).
.pei_design <- function(d, cells, E, block) {
  j <- d$col[cells]
  M <- d$M[d$row[cells], , drop = FALSE]
  B <- cbind(M, E[j] * M)
  if (!block) return(unname(B))
  Z <- matrix(0, length(cells), ncol(B) * ncol(d$Y))
  for (k in unique(j))
    Z[j == k, (k - 1L) * ncol(B) + seq_len(ncol(B))] <- B[j == k, , drop = FALSE]
  Z
}

.pei_other <- function(d, tr, te, X, E, block, opt) {
  model <- opt$model
  package <- switch(model, RR = , LASSO = , EN = "glmnet", RF = "randomForest",
                    GBM = "lightgbm", SVM = "e1071", "BGLR")
  if (!requireNamespace(package, quietly = TRUE)) stop("Install ", package, " for ", model)
  cells <- c(tr, te)
  B <- .pei_design(d, cells, E, block)
  a <- seq_along(tr)
  b <- length(tr) + seq_along(te)
  y <- d$Y[tr]
  if (package == "BGLR") {
    eta <- list()
    if (ncol(X) > 1L) eta <- list(list(X = X[cells, -1, drop = FALSE], model = "FIXED"))
    if (model %in% c("RKHS", "MKRKHS")) {
      D <- as.matrix(stats::dist(B))^2 / ncol(B)
      hs <- if (model == "RKHS") 0.5 else sqrt(c(0.2, 0.5, 0.8))
      for (h in hs) eta[[length(eta) + 1L]] <- list(K = exp(-h * D), model = "RKHS")
    } else {
      keep <- apply(B[a, , drop = FALSE], 2L, stats::var) > 0
      method <- switch(model, BA = "BayesA", BB = "BayesB", BC = "BayesC", model)
      eta[[length(eta) + 1L]] <- list(X = B[, keep, drop = FALSE], model = method)
    }
    tmp <- tempfile("MMGS-")
    if (!dir.create(tmp)) stop("Cannot create BGLR scratch directory")
    on.exit(unlink(tmp, recursive = TRUE))
    fit <- BGLR::BGLR(y = c(y, rep(NA_real_, length(te))), ETA = eta,
                      saveAt = file.path(tmp, "fit-"), verbose = FALSE,
                      nIter = opt$nIter, burnIn = opt$burnIn, thin = opt$thin)
    return(fit$yHat[b])
  }
  design <- cbind(X[cells, -1, drop = FALSE], B)
  colnames(design) <- paste0("x", seq_len(ncol(design)))
  x <- design[a, , drop = FALSE]
  new <- design[b, , drop = FALSE]
  if (package == "glmnet") {
    alpha <- switch(model, RR = 0, LASSO = 1, EN = opt$ENalpha)
    ids <- unique(d$row[tr])
    if (length(ids) < 3L) stop("glmnet needs at least 3 training lines")
    folds <- sample(rep_len(seq_len(min(10L, length(ids))), length(ids)))
    fit <- glmnet::cv.glmnet(x, y, alpha = alpha, standardize = FALSE,
                            foldid = folds[match(d$row[tr], ids)],
                            penalty.factor = c(rep(0, ncol(X) - 1L), rep(1, ncol(B))))
    return(as.numeric(stats::predict(fit, newx = new, s = "lambda.min")))
  }
  if (model == "RF") fit <- randomForest::randomForest(x = x, y = y)
  if (model == "SVM")
    fit <- e1071::svm(x, y, type = "nu-regression", kernel = opt$kernel,
                     gamma = opt$gamma, cost = opt$SVM_cost, scale = FALSE)
  if (model == "GBM") {
    params <- utils::modifyList(list(objective = "regression", verbosity = -1L),
                                if (is.null(opt$GBM_params)) list() else opt$GBM_params)
    fit <- lightgbm::lgb.train(params = params, data = lightgbm::lgb.Dataset(x, label = y),
                               nrounds = opt$GBM_rounds)
  }
  as.numeric(stats::predict(fit, new))
}

.pei_options <- function(model, structure, standardize, methods, ENalpha, SVM_cost,
                         gamma, kernel, nIter, burnIn, thin, GBM_params, GBM_rounds) {
  if (!methods %in% c("RM.G", "RM.E", "RM.GE")) stop("Unknown PEI methods")
  model <- match.arg(model, c("rrBLUP", "GBLUP", "rrBLUPJ", "RRJ", "RR", "EN",
                              "LASSO", "BA", "BB", "BC", "BL", "BRR", "RKHS",
                              "MKRKHS", "SVM", "RF", "GBM", "LightGBM"))
  if (model == "rrBLUPJ") model <- "rrBLUP"
  if (model == "RRJ") model <- "RR"
  if (model == "LightGBM") model <- "GBM"
  if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize))
    stop("standardize_E must be TRUE or FALSE")
  list(model = model, block = match.arg(structure, c("block", "shared")) == "block",
       standardize = standardize, ENalpha = ENalpha, SVM_cost = SVM_cost,
       gamma = gamma, kernel = kernel, nIter = nIter, burnIn = burnIn,
       thin = thin, GBM_params = GBM_params, GBM_rounds = GBM_rounds)
}

.pei_fit <- function(d, train, test, opt) {
  tr <- which(train)
  te <- which(test)
  if (!length(tr) || !length(te) || any(train & test) || anyNA(d$Y[tr]))
    stop("Need non-overlapping training and target cells, with observed training values")
  idx <- .pei_index(d, train, opt$standardize)
  # Interpret the environmental main effect in eq. 7 as beta_E * E.
  # Affine reparameterization of X improves conditioning; E in H is raw by default.
  X <- matrix(1, length(d$Y), 1L)
  if (any(idx$z != 0)) X <- cbind(X, idx$z[d$col])
  if (opt$model %in% c("rrBLUP", "GBLUP")) {
    H <- 1 + tcrossprod(idx$E)
    if (opt$block) H[row(H) != col(H)] <- 0
    ans <- .pei_blup(d, tr, te, X, H, opt$block)
  } else {
    ans <- list(pred = .pei_other(d, tr, te, X, idx$E, opt$block, opt),
                lambda = NA_real_)
  }
  if (length(ans$pred) != length(te) || any(!is.finite(ans$pred)))
    stop("Invalid model predictions")
  ans$info <- data.frame(idx$info, model = opt$model,
                         structure = if (opt$block) "block" else "shared",
                         n_train = length(tr), n_test = length(te), lambda = ans$lambda)
  ans
}

.pei_cor <- function(y, pred) {
  ok <- is.finite(y) & is.finite(pred)
  if (sum(ok) < 2L || !diff(range(y[ok])) || !diff(range(pred[ok]))) return(NA_real_)
  stats::cor(y[ok], pred[ok])
}

.pei_warn <- function(opt) {
  if (opt$block && opt$model %in% c("rrBLUP", "GBLUP", "RR", "EN", "LASSO"))
    warning("Eq. 16 has independent blocks. An unseen environment receives only ",
            "the fixed mean; use pei_structure='shared' for a transferable extension.",
            call. = FALSE)
}

.pei_cv <- function(d, opt, methods, fold, reshuffle) {
  Y <- d$Y
  nr <- nrow(Y)
  nc <- ncol(Y)
  known <- !is.na(Y)
  if (any(!rowSums(known)) || any(!colSums(known)))
    stop("Remove wholly missing lines/environments for CV; use MMPrdM to predict them")
  by_line <- methods != "RM.E"
  by_env <- methods != "RM.G"
  if (by_env) .pei_warn(opt)
  folds <- if (by_line) .pei_count(fold, "fold", 2L) else 1L
  if (folds > nr) stop("fold exceeds number of lines")
  nrep <- if (by_line) .pei_count(reshuffle, "reshuffle") else 1L
  within <- matrix(NA_real_, nrep, nc, dimnames = list(NULL, colnames(Y)))
  across <- numeric(nrep)
  records <- vector("list", nrep)
  log <- list()
  for (r in seq_len(nrep)) {
    group <- if (by_line) sample(rep_len(seq_len(folds), nr)) else rep(1L, nr)
    pred <- matrix(NA_real_, nr, nc)
    for (f in seq_len(folds)) {
      held <- matrix(group == f, nr, nc)
      for (k in if (by_env) seq_len(nc) else 0L) {
        site <- if (by_env) col(Y) == k else matrix(TRUE, nr, nc)
        test <- held & site & known
        if (!any(test)) next
        train <- known
        if (by_line) train[held] <- FALSE
        if (by_env) train[site] <- FALSE
        fit <- .pei_fit(d, train, test, opt)
        pred[test] <- fit$pred
        log[[length(log) + 1L]] <- data.frame(rep_id = r, fold = f,
          held_env = if (by_env) colnames(Y)[k] else NA_character_, fit$info)
      }
    }
    if (anyNA(pred[known])) stop("Incomplete out-of-fold predictions")
    within[r, ] <- vapply(seq_len(nc), function(j) .pei_cor(Y[, j], pred[, j]), numeric(1L))
    across[r] <- .pei_cor(Y, pred)
    records[[r]] <- data.frame(Obs = Y[known], Pre = pred[known],
      col = grDevices::heat.colors(nc)[d$col[known]], Envs = colnames(Y)[d$col[known]],
      line_code = rownames(Y)[d$row[known]], rep_id = r, fold = group[d$row[known]])
  }
  # Keep the original three positional results, including the last replicate.
  list(outforfigure = records[[nrep]], r_within = within, r_across = across,
       predictions = do.call(rbind, records), fits = do.call(rbind, log))
}

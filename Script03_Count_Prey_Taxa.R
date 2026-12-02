### Script objectives:
### This script contains a generalized function to analyze the coralsnake diet
### dataset based on prey categories.

## Prepare working directories
path <- "/PATH/"
setwd(path)

## Import dataset
setwd("/PATH/Datasets")
coral <- read.csv('Micrurus_squamatabase_data_JLL_R1.csv')
coral[coral == ""] <- NA
xx <- coral
xx <- xx[is.na(xx$prey_traditional) == FALSE,]
colnames(xx)[1] <- 'obs'

## Choose prey category you want to analyze (in this case, lizards)
unique(xx$prey_traditional)
yy <- xx[xx$prey_traditional == "lizards",]

## Count unique prey items in category
prey <- unique(yy$prey)
count_mat <- matrix(0, nrow=length(prey), ncol=1)
rownames(count_mat) <- prey
colnames(count_mat) <- "Count"

yy$predator_count[is.na(yy$predator_count)] <- 1
yy$prey_count[is.na(yy$prey_count)] <- 1

for(y in 1:nrow(count_mat)){
  sp <- rownames(count_mat)[y]
  df <- yy[yy$prey == sp, ]
  for( jj in 1:length(df$obs)){
    uv <- df$predator_voucher[jj]
    vv <- match(df$predator_voucher, uv)
    ww <- which(vv == 1)
    tmp <- df[ww, ]
    if( any(is.na(tmp$predator_voucher)) == TRUE ){
      isEqual <- df$predator_count[jj] == df$prey_count[jj]
      if( isEqual == FALSE ){
        count_mat[y, 1] <- count_mat[y, 1] + df$predator_count[jj]
      } else if( isEqual == TRUE ){
        count_mat[y, 1] <- count_mat[y, 1] + df$prey_count[jj]
      }
    } else if( any(is.na(tmp$predator_voucher)) == FALSE ){
      count_row <- nrow(tmp)
      if(count_row == 1){
        count_mat[y, 1] <- count_mat[y, 1] + df$prey_count[jj]
      } else if(jj == ww[1]){
        count_mat[y, 1] <- count_mat[y, 1] + df$prey_count[jj]
      } else if(jj != ww[1]){
        prey <- df$prey[jj]
        if(prey == tmp$prey[1]){
          count_mat[y, 1] <- count_mat[y, 1] + 0
        } else {
          count_mat[y, 1] <- count_mat[y, 1] + df$prey_count[jj]
        }
      }
    } 
  }
}

## Summarize results
prey <- count_mat
prey[order(prey),]

## End script

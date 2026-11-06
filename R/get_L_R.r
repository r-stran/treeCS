get_L_R <- function(df,csplit,v,s,k){ 
    if (k == -1){         
        left  <- df[[v]] < s
    } else if (k == 1){
        left  <- df[[v]] >= s 
    } else if (k > 1){
        l <- csplit[as.integer(s), 1:k]
        levs <- levels(df[[v]])
        left_levels <- levs[l == 1]
        left <- df[[v]] %in% left_levels       
    }
    list(left = left, right = !left)
}
# output list idx for:  L, R
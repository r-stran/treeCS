# ======== LEFT AND RIGHT CHILD MEMBERSHIP ======== #
# output list idx for:  L, R

get_L_R <- function(df, csplit, v, s, k) {
    if (k == -1) {
        left <- df[[v]] < s
    } else if (k == 1) {
        left <- df[[v]] >= s
    } else if (k > 1) {
        l <- csplit[as.integer(s), 1:k]
        left <- df[[v]] %in% levels(df[[v]])[l == 1]
    }

    list(left = left, right = !left)
}
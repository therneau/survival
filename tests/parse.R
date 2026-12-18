# This is a test of the parsecovar functions. Give them edge case formulas and
#  make sure they work
#
# These routines are not exported, hence the :::
#
library(survival)
aeq <- function(x, y, ...) all.equal(as.vector(x), as.vector(y), ...)

states <- c("A-N-", "A-N+", "A+N-", "A+N+", "dementia", "death")
tmat <- matrix(0, 6,6, dimnames=list(states, states))
tmat[1, 2:3] <- 1
tmat[2, 4:5] <- 1
tmat[3, 4]  <- 1
tmat[4, 5] <-1
tmat[1:5, 6] <- 1  # all can die
# tmat is a fake survcheck(...)$transitions object, the parsecovar routines
#  only take note of 0 vs non-zero

alias <- data.frame(
    A = c(1,1,2,2,3,3),
    state= states,
    N= c(1,2,1,2,NA, NA),
    Dead= c(0,0,0,0,0,1))

flist <- list(
    1:2 + 3:4 ~ sex +1 /common,
    "A-N-":(dementia + death) ~ ns(age, df=3),
    c(1,2):state("A-N+", "death") ~ weight,
    N(2): death ~ weight*zed / shared
    )

fterm <- terms(Surv2(time, state) ~ age + sex + ns(age, df=3) + weight*zed)
dformula <- Surv2(time, state) ~ age  # default formula
fterm <- terms(fterm)

p1 <- survival:::parsecovar1(flist)
p2 <- survival:::parsecovar2(p1, alias, dformula, fterm, tmat, states)

# There are sum(tmat>0) =11 observed  transition types. In the usual column
# major order of R
trname <- outer(1:6, 1:6, paste, sep=':')[tmat>0]
trname

aeq(names(p2$phbaseline), trname)
aeq(colnames(p2$tmap), trname)

# formula 1 sets the baselines for 1:2 and 3:4 to be the same
# formula 4 sets 2:6 and 4:6 the same, and creates an automatic variable
# this leaves 9 baselines for the 11 transtions
aeq(p2$tmap[1,], c(1,2,3,1, 4,5,6,7,8,7,9))
aeq(p2$phbaseline, c(0,0,0,0,0,0,0, 0,0,8,0))
# The baseline formula sets age for all transitions
all(p2$tmap["age",] >0)

# formula 1 sets sex equal for 1:2 and 3:4
p2$tmap["sex", "1:2"] == p2$tmap["sex", "3:4"]
all(p2$tmap["sex", !(trname %in% c("1:2", "3:4"))] ==0)

p2$tmap  # Checked out by hand, make sure it repeats
# Notes: the A-N-:dementia transition implicit in line 2 is not in tmat, so
#  is ignored
# The A-N+:A-N+ implicit in line 3 is also ignored
# The shared option does not imply common coefficients

# 
#
# Plot the parse tree for a formula or portion thereof
# This is really useful for debugging: the parsecovar routines walk up
#   and down parse trees.  Even though not used explicitly above, it was
#   much used when making the above work, so we retain it here.
ptplot <- function(x, depth=0, ...) {
    if (class(x) == 'call' || class(x)=='formula') {
        temp <- lapply(x[-1], ptplot, depth=depth+1)
        ypos <- lapply(temp, function(x) x$pos)
        offset <- c(0, cumsum(unlist(lapply(ypos, max))))
        if (length(ypos) > 1) {
            for (i in 2:length(ypos)) 
                ypos[[i]] <- ypos[[i]] + offset[i]
        }
            
        mypos = mean(unlist(lapply(ypos, function(x) x[1])))
        rlist <- list(pos= c(mypos, unlist(ypos)),
             depth=c(depth, unlist(lapply(temp, function(x) x$depth))),
             string=c(paste(class(x), deparse(x[[1]]), sep=': '), 
                      unlist(lapply(temp, function(x) x$string))),
             connect.n = c(length(temp),
                           unlist(lapply(temp, function(x) x$connect.n))),
             connect.y = c(unlist(lapply(ypos, function(x) x[1])) - mypos,
                           unlist(lapply(temp, function(x) x$connect.y))))
        }

    else if (class(x) == '(') {
        temp <- ptplot(x[[2]], depth+1)
        rlist <- list(pos=c(temp$pos[1], temp$pos),
                      depth= c(depth, temp$depth),
                      string=c( '(: (', temp$string),
                      connect.n = c(1, temp$connect.n),
                      connect.y = c(0, temp$connect.y))
        }

    else if (is.recursive(x)) {
        rlist <- list(pos=1,
                      depth= depth,
                      string= paste("List:", names(x), collapse=' '),
                      connect.n=0)
        }
    else rlist <- list(pos=1,
                       depth= depth,
                       string= ifelse(is.name(x)|| is.numeric(x), as.character(x),
                                      paste(class(x), x, sep=': ')),
                       connect.n=0)

    if (depth>0) return(rlist)  # recur the function
    else {
        #
        # plot the results
        #
        frame()
        pdepth <- -1 * rlist$depth  # plot larger depths lower on the graph
        par(usr=c(range(rlist$pos), range(pdepth))+ c(-.8,.8,-.5, .5))
        text(rlist$pos, pdepth, rlist$string, ...)
        
        j <- 0
        for (i in 1:length(rlist$pos)) {
            k <- rlist$connect.n[i]
            if (k>0) {
                segments(rep(rlist$pos[i],k), 
                         rep(pdepth[i], k) -.2,
                         rlist$connect.y[j+ 1:k] + rlist$pos[i],
                         rep(pdepth[i], k) -.8, ...)
               j <- j+k
                }
            }
        invisible(rlist)
        }
    }

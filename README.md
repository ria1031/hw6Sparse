
# hw6Sparse

`hw6Sparse` implements an S4 class `sparse_numeric` for efficiently
storing and working with sparse numeric vectors. It provides:

- Arithmetic: `sparse_add()`, `sparse_sub()`, `sparse_mult()`
- Dot product: `sparse_crossprod()`
- Methods: `mean()`, `norm()`, `standardize()`
- Coercions to and from base R numeric vectors

## Example

\`\`\`r library(hw6Sparse)

x \<- as(c(0, 3, 0, -2, 0, 5), “sparse_numeric”)

x mean(x) norm(x) z \<- standardize(x) as(z, “numeric”)

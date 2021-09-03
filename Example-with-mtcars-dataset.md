We use the build-in dataset `mtcars`:

```{r mtcars}
head(mtcars, n = 6L)
```

Let's take a look at the unique values for each variable to determine the corresponding data type.

```{r unique}
apply(mtcars, 2, table)
```


Then we can estimate the latent correlation matrix for all variables of `mtcars` by using `latentcor` function.

```{r mtcars_estimation}
estimate_mtcars = latentcor(mtcars, types = c("con", "ter", "con", "con", "con", "con", "con", "bin", "bin", "ter", "con"))
```

Note that the determination of variable types can also be done automatically by `latentcor` package using `get_types` function:
```{r mtcars_types, message = FALSE}
get_types(mtcars)
```
This function is run automatically inside `latentcor` if the `types` are not supplied by the user, however the automatic determination of types takes extra time, so we recommend to specify `types` explicitly if they are known in advance.

The output of `latentcor` for `mtcars`:

```{r mtcars_estimation_output}
names(estimate_mtcars)
```

  - `zratios`: zratios for corresponding variables in `mtcars`.

```{r mtcars_zratios}
estimate_mtcars$zratios
```

  - `K`: Kendall $\tau$ ($\tau_{a}$) correlation matrix for variables in `mtcars`. 
  
```{r mtcars_Kendall}
estimate_mtcars$K
```  

  - `Rpointwise`: matrix of pointwise estimated correlations for `mtcars`.

```{r mtcars_latent_correlation_pointwise}
estimate_mtcars$Rpointwise
``` 

  - `R`: estimated final latent correlation matrix for `mtcars`.

```{r mtcars_latent_correlation}
estimate_mtcars$R
``` 

  - `plotR`: NULL by default as `showplot = FALSE` in `latentcor`. Otherwise displays a heatmap of latent correlation matrix for `mtcars` (See [heatmap of latent correlation (approx) for mtcars](https://rpubs.com/mingzehuang/797937)).

```{r mtcars_heatmap}
estimate_mtcars$plotR
``` 
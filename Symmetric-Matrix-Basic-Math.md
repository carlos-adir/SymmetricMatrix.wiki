## What is a symmetric matrix

Symmetric matrix is a square matrix such that the value of ```M[i, j] = M[j, i]``` for all ```i<j```. Another way to verify if a matrix is a symmetric, is when the matrix is the same as its transpose.
An exemple of symmetric matrix is given by:

<p align="center">
<img src="https://latex.codecogs.com/gif.image?\dpi{120}&space;\bg_white&space;M&space;=\begin{bmatrix}4&space;&&space;8&space;&&space;12&space;\\8&space;&&space;25&space;&&space;42&space;\\12&space;&&space;42&space;&&space;97\end{bmatrix}&space;" title="\bg_white M =\begin{bmatrix}4 & 8 & 12 \\8 & 25 & 42 \\12 & 42 & 97\end{bmatrix} " />
</p>

It's possible to write ```M``` as a multiplication of matrix, using the ```LDL``` decomposition:

<p align="center">
<img src="https://latex.codecogs.com/gif.image?\dpi{120}&space;\bg_white&space;M&space;=\begin{bmatrix}4&space;&&space;8&space;&&space;12&space;\\8&space;&&space;25&space;&&space;42&space;\\12&space;&&space;42&space;&&space;97\end{bmatrix}&space;=\begin{bmatrix}1&space;&&space;0&space;&&space;0&space;\\2&space;&&space;1&space;&&space;0&space;\\3&space;&&space;2&space;&&space;1\end{bmatrix}&space;\begin{bmatrix}4&space;&&space;0&space;&&space;0&space;\\0&space;&&space;9&space;&&space;0&space;\\0&space;&&space;0&space;&&space;25\end{bmatrix}&space;\begin{bmatrix}1&space;&&space;2&space;&&space;3&space;\\0&space;&&space;1&space;&&space;2&space;\\0&space;&&space;0&space;&&space;1\end{bmatrix}&space;=&space;L&space;\cdot&space;D&space;\cdot&space;L^{T}&space;" title="\bg_white M =\begin{bmatrix}4 & 8 & 12 \\8 & 25 & 42 \\12 & 42 & 97\end{bmatrix} =\begin{bmatrix}1 & 0 & 0 \\2 & 1 & 0 \\3 & 2 & 1\end{bmatrix} \begin{bmatrix}4 & 0 & 0 \\0 & 9 & 0 \\0 & 0 & 25\end{bmatrix} \begin{bmatrix}1 & 2 & 3 \\0 & 1 & 2 \\0 & 0 & 1\end{bmatrix} = L \cdot D \cdot L^{T} " />
</p>

or with the [Cholesky decomposition][choleskylink], we have only one matrix ```L```

<p align="center">
<img src="https://latex.codecogs.com/gif.image?\dpi{120}&space;\bg_white&space;M&space;=\begin{bmatrix}4&space;&&space;8&space;&&space;12&space;\\8&space;&&space;25&space;&&space;42&space;\\12&space;&&space;42&space;&&space;97\end{bmatrix}&space;=\begin{bmatrix}2&space;&&space;0&space;&&space;0&space;\\4&space;&&space;3&space;&&space;0&space;\\6&space;&&space;6&space;&&space;5\end{bmatrix}&space;\begin{bmatrix}2&space;&&space;4&space;&&space;6&space;\\0&space;&&space;3&space;&&space;6&space;\\0&space;&&space;0&space;&&space;5\end{bmatrix}&space;=&space;L&space;\cdot&space;L^{T}&space;" title="\bg_white M =\begin{bmatrix}4 & 8 & 12 \\8 & 25 & 42 \\12 & 42 & 97\end{bmatrix} =\begin{bmatrix}2 & 0 & 0 \\4 & 3 & 0 \\6 & 6 & 5\end{bmatrix} \begin{bmatrix}2 & 4 & 6 \\0 & 3 & 6 \\0 & 0 & 5\end{bmatrix} = L \cdot L^{T} " />
</p>

From now on, we are going to use the ```LDL``` decomposition and always when we have a matrix ```L```, it's going to be a lower diagonal matrix: 

<p align="center">
<img src="https://latex.codecogs.com/gif.image?\dpi{120}&space;\bg_white&space;L&space;=&space;\begin{bmatrix}1&space;&&space;0&space;&&space;0&space;&&space;\cdots&space;&&space;0&space;&&space;0\\L_{21}&space;&&space;1&space;&&space;0&space;&&space;\cdots&space;&&space;0&space;&&space;0&space;\\L_{31}&space;&&space;L_{32}&space;&&space;1&space;&&space;\cdots&space;&&space;0&space;&&space;0&space;\\\vdots&space;&&space;\vdots&space;&&space;\vdots&space;&&space;\ddots&space;&&space;\vdots&space;&&space;\vdots&space;\\L_{n-1,1}&space;&&space;L_{n-1,2}&space;&&space;L_{n-1,3}&space;&&space;\cdots&space;&&space;1&space;&&space;0&space;\\L_{n1}&space;&&space;L_{n2}&space;&&space;L_{n3}&space;&&space;\cdots&space;&&space;L_{n,n-1}&space;&&space;1&space;\end{bmatrix}" title="\bg_white L = \begin{bmatrix}1 & 0 & 0 & \cdots & 0 & 0\\L_{21} & 1 & 0 & \cdots & 0 & 0 \\L_{31} & L_{32} & 1 & \cdots & 0 & 0 \\\vdots & \vdots & \vdots & \ddots & \vdots & \vdots \\L_{n-1,1} & L_{n-1,2} & L_{n-1,3} & \cdots & 1 & 0 \\L_{n1} & L_{n2} & L_{n3} & \cdots & L_{n,n-1} & 1 \end{bmatrix}" />
</p>

There are some advantages when using this type of matrix that we will see later, but for now, when we use this type of matrix we can easily solve a linear system.
Normally the cost to inverse any matrix using [Gauss Elimination][gausslink] is ```(2/3)n^3``` operations.
But the cost to inverse a symmetric matrix using Gauss Elimination is ```(1/3)n^3``` operations.

[choleskylink]: https://en.wikipedia.org/w/index.php?title=Cholesky_decomposition&oldid=1046948641
[gausslink]: https://en.wikipedia.org/w/index.php?title=Gaussian_elimination&oldid=1041063988
## LDL transformation

We have a symmetric matrix ```M``` given by:

<p align="center">
<img src="https://latex.codecogs.com/gif.image?\dpi{120}&space;\bg_white&space;M&space;=&space;\begin{bmatrix}m_{11}&space;&&space;m_{12}&space;&&space;m_{13}&space;&&space;\cdots&space;&&space;m_{1n}&space;\\m_{21}&space;&&space;m_{22}&space;&&space;m_{23}&space;&&space;\cdots&space;&&space;m_{2n}&space;\\m_{31}&space;&&space;m_{32}&space;&&space;m_{33}&space;&&space;\cdots&space;&&space;m_{3n}&space;\\\vdots&space;&&space;\vdots&space;&&space;\vdots&space;&&space;\ddots&space;&&space;\vdots&space;\\m_{n1}&space;&&space;m_{n2}&space;&&space;m_{n3}&space;&&space;\cdots&space;&&space;m_{nn}\end{bmatrix}&space;" title="\bg_white M = \begin{bmatrix}m_{11} & m_{12} & m_{13} & \cdots & m_{1n} \\m_{21} & m_{22} & m_{23} & \cdots & m_{2n} \\m_{31} & m_{32} & m_{33} & \cdots & m_{3n} \\\vdots & \vdots & \vdots & \ddots & \vdots \\m_{n1} & m_{n2} & m_{n3} & \cdots & m_{nn}\end{bmatrix} " />
</p>

And therefore we have the two matrix:

<p align="center">
<img src="https://latex.codecogs.com/gif.image?\dpi{120}&space;\bg_white&space;L&space;=&space;\begin{bmatrix}1&space;&&space;0&space;&&space;0&space;&&space;\cdots&space;&&space;0&space;\\l_{21}&space;&&space;1&space;&&space;0&space;&&space;\cdots&space;&&space;0&space;\\l_{31}&space;&&space;l_{32}&space;&&space;1&space;&&space;\cdots&space;&&space;0&space;\\\vdots&space;&&space;\vdots&space;&&space;\vdots&space;&&space;\ddots&space;&&space;\vdots&space;\\l_{n1}&space;&&space;l_{n2}&space;&&space;l_{n3}&space;&&space;\cdots&space;&&space;1\end{bmatrix}&space;;&space;\&space;\&space;\&space;\&space;\&space;\&space;\&space;\&space;\&space;\&space;\&space;\&space;\&space;\&space;\&space;D&space;=&space;\begin{bmatrix}d_{1}&space;&&space;0&space;&&space;0&space;&&space;\cdots&space;&&space;0&space;\\0&space;&&space;d_{2}&space;&&space;0&space;&&space;\cdots&space;&&space;0&space;\\0&space;&&space;0&space;&&space;d_{3}&space;&&space;\cdots&space;&&space;0&space;\\\vdots&space;&&space;\vdots&space;&&space;\vdots&space;&&space;\ddots&space;&&space;\vdots&space;\\0&space;&&space;0&space;&&space;0&space;&&space;\cdots&space;&&space;d_{n}&space;\end{bmatrix}&space;" title="\bg_white L = \begin{bmatrix}1 & 0 & 0 & \cdots & 0 \\l_{21} & 1 & 0 & \cdots & 0 \\l_{31} & l_{32} & 1 & \cdots & 0 \\\vdots & \vdots & \vdots & \ddots & \vdots \\l_{n1} & l_{n2} & l_{n3} & \cdots & 1\end{bmatrix} ; \ \ \ \ \ \ \ \ \ \ \ \ \ \ \ D = \begin{bmatrix}d_{1} & 0 & 0 & \cdots & 0 \\0 & d_{2} & 0 & \cdots & 0 \\0 & 0 & d_{3} & \cdots & 0 \\\vdots & \vdots & \vdots & \ddots & \vdots \\0 & 0 & 0 & \cdots & d_{n} \end{bmatrix} " />
</p>

We want that <img src="https://latex.codecogs.com/gif.image?\dpi{120}&space;\bg_white&space;LDL^T&space;=&space;M" title="\bg_white LDL^T = M" />, and to do so, we need to have:

<p align="center">
<img src="https://latex.codecogs.com/gif.image?\dpi{120}&space;\bg_white&space;\begin{align*}m_{ii}&space;&&space;=&space;d_{i}&space;&plus;&space;\sum_{j=1}^{i-1}&space;d_{j}&space;\cdot&space;l_{ij}^2&space;\\m_{ij}&space;&&space;=&space;d_{j}&space;\cdot&space;l_{ij}&space;&plus;&space;\sum_{k=1}^{j-1}&space;d_{k}&space;\cdot&space;l_{ik}&space;\cdot&space;l_{jk}\end{align}" title="\bg_white \begin{align*}m_{ii} & = d_{i} + \sum_{j=1}^{i-1} d_{j} \cdot l_{ij}^2 \\m_{ij} & = d_{j} \cdot l_{ij} + \sum_{k=1}^{j-1} d_{k} \cdot l_{ik} \cdot l_{jk}\end{align}" />
</p>

And if we isolate the values of ```d``` and ```l```, we get

<p align="center">
<img src="https://latex.codecogs.com/gif.image?\dpi{120}&space;\bg_white&space;\begin{align*}d_{i}&space;&&space;=&space;m_{ii}&space;-&space;\sum_{j=1}^{i-1}&space;d_{j}&space;\cdot&space;l_{ij}^2&space;\\l_{ij}&space;&&space;=&space;\dfrac{1}{d_{j}}&space;\cdot&space;\left(m_{ij}&space;-&space;\sum_{k=1}^{j-1}&space;\cdot&space;l_{jk}&space;\cdot&space;l_{ik}\right)\end{align*}&space;" title="\bg_white \begin{align*}d_{i} & = m_{ii} - \sum_{j=1}^{i-1} d_{j} \cdot l_{ij}^2 \\l_{ij} & = \dfrac{1}{d_{j}} \cdot \left(m_{ij} - \sum_{k=1}^{j-1} \cdot l_{jk} \cdot l_{ik}\right)\end{align*} " />
</p>

And therefore, the code in python for a given symmetric matrix ```M``` of size ```n``` is

```python
def M2Ld(M):
    n = M.shape[0]
    d = np.zeros(n)
    L = np.eye(n)

    d[0] = M[0, 0]
    for i in range(1, n):
        for j in range(i):
            soma = np.sum(d[:j] * L[j, :j] * L[i, :j])
            L[i, j] = (M[i, j] - soma) / d[j]
        d[i] = M[i, i] - np.sum(d[:i] * L[i, :i]**2)
    return L, d
```
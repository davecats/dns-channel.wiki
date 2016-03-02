## kolmogorov.cpl 

CPL program to compute the generalized kolmogorov equation as in [Marati, Casciola & Piva, JFM (2004)](http://journals.cambridge.org/action/displayAbstract?fromPage=online&aid=267004&fileId=S0022112004001818). The results can be represented as in [Cimarelli, De Angelis & Casciola, JFM (2013)](http://journals.cambridge.org/action/displayAbstract?fromPage=online&aid=8807427&fileId=S0022112012005289) through the little post-processing Python script kolmogorov.py.

The Kolmogorov equation to be computed reads as follows:

div[ Phi(rx,ry,rz,Yc) ] = Xi(rx,ry,rz,Yc)

where Phi(rx,ry,rz,Yc)=PhiR+ PhiC is the four-dimensional energy hyper-flux along the three scales (rx,ry,rz) and in space along the only non-homogeneous direction Yc.

### the scale flux ![](http://www.sciweavers.org/tex2img.php?eq=%5Cphi_r&bc=White&fc=Black&im=png&fs=18&ff=modern&edit=0)

The scale flux consists of three terms

1. \<delta u^2 delta **u**\> - the turbulent term - which expanded into its components is \<delta u^2 delta ui\>
The term delta u^2 = (delta ui)\*(delta ui) can be easily computed by subtracting the original signal in Fourier space to a shifted version of itself as follows:

      ![](http://www.sciweavers.org/tex2img.php?eq=F%20%5Cleft%5C%7B%20%5Cdelta%20u_i%20%5Cright%5C%7D%3D%20%20%5Chat%7Bu%7D_i%5E%5Cprime%20-%20%5Chat%7Bu%7D_i%20%3D%20%20%5Csum_%7Bp%3D0%7D%5E%7Bnx%7D%20%5Csum_%7Bq%3D-nz%7D%5E%7Bnz%7D%20%20e%5E%7B2%5Cpi%20%5Cmathrm%7Bi%7D%20%5Cleft%28%20p%20%5Cfrac%7Bix%7D%7Bnx%7D%20%2B%20q%20%5Cfrac%7Biz%7D%7Bnz%7D%20%5Cright%29%20%7D%20%5Chat%7Bu%7D_i%28ix%2Ciz%2Cy%5E%5Cprime%29%20-%20%5Csum_%7Bp%3D0%7D%5E%7Bnx%7D%20%20%5Csum_%7Bq%3D-nz%7D%5E%7Bnz%7D%20%5Chat%7Bu%7D_i%28ix%2Ciz%2Cy%29&bc=White&fc=Black&im=png&fs=12&ff=modern&edit=0)

      the product in physical space required to compute the turbulent term is a costly convolution in Fourier-space. Thus, the term is more conveniently computed in a pseudo-spectral way. Then, delta u^2 will be multiplied with  delta ui to result into the i-component of the turbulent term <delta u^2 delta ui> .

2. \<delta u^2 delta **U**\> - the mean term. In a channel flow with mean streamwise velocity **only** it reduces to \<delta u^2 delta U\>, where only mean velocity differences in ry are non-zero. This term can be computed similarly to term 1, as far as (delta u^2) is concerned. The only difference is in the physical-space multiplication of (delta u^2) with delta U. It is interesting to note that, since U=U(y) only, only points at ry#0 will give nonzero fluxes.

3. 2\*nu\*grad(delta u^2) - the viscous term. To compute this term one just need the [delta u^2] term, which has already been compute ad steps 1 and two. However, the derivatives of the velocity differences (delta u), (delta v) and (delta w) need to be computed. In ry-direction this means a stencil of velocity differences for iyc-a <= iyc <= iyc+1 needs to be saved to compute the derivative in this scale direction with finite differences. In the rx and rz direction, one simply needs to derive in Fourier, which corresponds to phase shifting the Fourier data by i*alfa0 and i*beta0 respectively.
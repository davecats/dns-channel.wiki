## kolmogorov.cpl 

CPL program to compute the generalized kolmogorov equation as in [Marati, Casciola & Piva, JFM (2004)](http://journals.cambridge.org/action/displayAbstract?fromPage=online&aid=267004&fileId=S0022112004001818). The results can be represented as in [Cimarelli, De Angelis & Casciola, JFM (2013)](http://journals.cambridge.org/action/displayAbstract?fromPage=online&aid=8807427&fileId=S0022112012005289) through the little post-processing Python script kolmogorov.py.

The Kolmogorov equation to be computed reads as follows:

![equation](http://www.sciweavers.org/tex2img.php?eq=%5Cnabla_4%20%5Ccdot%20%5Cmathbf%7B%5Cphi%7D%5Cleft%28%20%5Cmathbf%7Br%7D%2C%20Y_c%20%5Cright%29%20%3D%20%5Cxi%5Cleft%28%20%5Cmathbf%7Br%7D%2C%20Y_c%20%5Cright%29&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0)

where ![](http://www.sciweavers.org/tex2img.php?eq=%5Cmathbf%7B%5Cphi%7D%5Cleft%28%20%5Cmathbf%7Br%7D%2C%20Y_c%20%5Cright%29&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0) is the four-dimensional energy hyper-flux along the three scales ![](http://www.sciweavers.org/tex2img.php?eq=%5Cleft%28%20r_x%2Cr_y%2Cr_z%20%5Cright%29&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0) and in space along the only non-homogeneous direction ![](http://www.sciweavers.org/tex2img.php?eq=Y_c&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0).

### the scale flux ![](http://www.sciweavers.org/tex2img.php?eq=%5Cphi_r&bc=White&fc=Black&im=png&fs=18&ff=mathdesign&edit=0)

The scale flux consists of three terms

1. ![](http://www.sciweavers.org/tex2img.php?eq=%5Cleft%3C%20%5Cdelta%20u%5E2%20%5Cdelta%5Cmathbf%7Bu%7D%20%5Cright%3E&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0) - the turbulent term - which expanded into its components is ![](http://www.sciweavers.org/tex2img.php?eq=%5Cleft%3C%20%5Cdelta%20u%5E2%20%5Cdelta%20u_i%20%5Cright%3E&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0).
The term ![](http://www.sciweavers.org/tex2img.php?eq=%5Cdelta%20u_i&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0) can be easily computed by subtracting the original signal in Fourier space to a shifted version of itself as follows:

      ![](http://www.sciweavers.org/tex2img.php?eq=F%20%5Cleft%5C%7B%20%5Cdelta%20u_i%20%5Cright%5C%7D%3D%20%20%5Chat%7Bu%7D_i%5E%5Cprime%20-%20%5Chat%7Bu%7D_i%20%3D%20%20%5Csum_%7Bp%3D0%7D%5E%7Bnx%7D%20%5Csum_%7Bq%3D-nz%7D%5E%7Bnz%7D%20%20e%5E%7B2%5Cpi%20%5Cmathrm%7Bi%7D%20%5Cleft%28%20p%20%5Cfrac%7Bix%7D%7Bnx%7D%20%2B%20q%20%5Cfrac%7Biz%7D%7Bnz%7D%20%5Cright%29%20%7D%20%5Chat%7Bu%7D_i%28ix%2Ciz%2Cy%5E%5Cprime%29%20-%20%5Csum_%7Bp%3D0%7D%5E%7Bnx%7D%20%20%5Csum_%7Bq%3D-nz%7D%5E%7Bnz%7D%20%5Chat%7Bu%7D_i%28ix%2Ciz%2Cy%29&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0)

      the product in physical space required to compute the turbulent term is a costly convolution in Fourier-space. Thus, the term is more conveniently computed in physical-space by an inverse FFT of ![](http://www.sciweavers.org/tex2img.php?eq=F%5Cleft%5C%7B%20%5Cdelta%20u_i%20%5Cright%5C%7D&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0). Then, ![](http://www.sciweavers.org/tex2img.php?eq=%5Cdelta%20u%5E2%20%3D%20%5Cdelta%20u_i%20%5Cdelta%20u_i&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0) will be multiplied with ![](http://www.sciweavers.org/tex2img.php?eq=%5Cdelta%20u_i%20&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0) to result into the i-component of the turbulent term ![](http://www.sciweavers.org/tex2img.php?eq=%5Cleft%3C%20%5Cdelta%20u%5E2%20%5Cdelta%20u_i%20%5Cright%3E&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0).

2. ![](http://www.sciweavers.org/tex2img.php?eq=%5Cleft%3C%20%5Cdelta%20u%5E2%20%5Cdelta%20%5Cmathbf%7BU%7D%20%5Cright%3E&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0) - the mean term. In a channel flow with mean streamwise velocity **only** it reduces to ![](http://www.sciweavers.org/tex2img.php?eq=%5Cleft%3C%20%5Cdelta%20u%5E2%20%5Cdelta%20U%20%5Cright%3E&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0), where only mean velocity differences in ry are non-zero. This term can be computed similarly to term 1, as far as ![](http://www.sciweavers.org/tex2img.php?eq=%5Cdelta%20u%5E2&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0) is concerned. The only difference is in the physical-space multiplication of ![](http://www.sciweavers.org/tex2img.php?eq=%5Cdelta%20u%5E2&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0) with ![](http://www.sciweavers.org/tex2img.php?eq=%5Cdelta%20U&bc=White&fc=Black&im=png&fs=12&ff=mathdesign&edit=0)

3. tutu
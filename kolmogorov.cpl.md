## kolmogorov.cpl 

CPL program to compute the generalized kolmogorov equation as in [Marati, Casciola & Piva, JFM (2004)](http://journals.cambridge.org/action/displayAbstract?fromPage=online&aid=267004&fileId=S0022112004001818). The results can be represented as in [Cimarelli, De Angelis & Casciola, JFM (2013)](http://journals.cambridge.org/action/displayAbstract?fromPage=online&aid=8807427&fileId=S0022112012005289) through the little post-processing Python script kolmogorov.py.

The Kolmogorov equation to be computed reads as follows:

div[ Phi(rx,ry,rz,Yc) ] = Xi(rx,ry,rz,Yc)

where Phi(rx,ry,rz,Yc)=PhiR+ PhiC is the four-dimensional energy hyper-flux along the three scales (rx,ry,rz) and in space along the only non-homogeneous direction Yc.

### the scale flux **phiR**

The scale flux consists of three terms:

1. \<delta u² delta **u**\> - the turbulent term - which expanded into its components is \<delta u² delta ui\>, where  delta u² = (delta ui)\*(delta ui). The term delta (delta ui) can be easily computed by subtracting the original signal in Fourier space to a shifted version of itself as follows:

       F{v\*}(irx,irz,iy) = ~ + {exp[2\*pi\*I\*(p\*ix/nx+q\*iz/nz)]-exp[2\*pi\*I\*(p\*ix/nx+q\*iz/nz)]}\*F{v}  FOR ALL p AND q

      Once delta u is ** The product in physical space required to compute the turbulent term is a costly convolution in Fourier-space. Thus, the term is more conveniently computed in a pseudo-spectral way. Then, delta u² will be multiplied with  delta ui to result into the i-component of the turbulent term <delta u² delta ui> .

2. \<delta u² delta **U**\> - the mean term. In a channel flow with mean streamwise velocity **only** it reduces to \<delta u² delta U\>, where only mean velocity differences in ry are non-zero. This term can be computed similarly to term 1, as far as (delta u²) is concerned. The only difference is in the physical-space multiplication of (delta u²) with delta U. It is interesting to note that, since U=U(y) only, only points at ry#0 will give nonzero fluxes.

3. 2\*nu\*grad(\<delta u²\>) - the viscous term. To compute this term one just need the [delta u²] term, which has already been compute ad steps 1 and two. However, the derivatives of the velocity differences (delta u), (delta v) and (delta w) need to be computed. In ry-direction this means a stencil of velocity differences for iyc-a <= iyc <= iyc+1 needs to be saved to compute the derivative in this scale direction with finite differences. In the rx and rz direction, one simply needs to derive in Fourier, which corresponds to phase shifting the Fourier data by i\*alfa0 and i\*beta0 respectively.


### the spatial flux **phiC**

The scale flux consists of three terms:


1. \<delta u² v\*\> - the turbulent term. v\* indicates the mid-point average v\*(0.5\*[r'+r])=[v(r')+v(r)]/2. The term delta u² has been already computed for phiR. This can be computed at the position (rx,rz,ry, Yc) similarly to (delta u), this time by summing the velocity at the position (x+ry/2,z+rz/2,y+ry/2,Yc) and the velocity at the position (x-ry/2,z-rz/2,y-ry/2,Yc). For the case ry=0 this means v\*=[v(x+rx/2,z+rz/2,0,Yc)+v(x-rx/2,z-rz/2,0,Yc)]/2. Since in the two homogeneous direction Fourier expansion is used, computing this sums for every (rx,rz) reduces to summing the velocity signal shifted by a quantity (rx/2,rz/2) with itself shifted by (-rx/2,-rz/2), similarly to what done for (delta u) in phiR, only with an additional factor 0.5 and different signs, this time all positive. We have

      F{v\*}(irx,irz,iy) = ~ + {exp[pi\*I\*(p\*ix/nx+q\*iz/nz)]+exp[pi\*I\*(p\*ix/nx+q\*iz/nz)]}\*F{v}  FOR ALL p AND q

2. 2\<delta p delta v\>/rho - the pressure term. Every quantities is computed in a completely analogous was as for the other terms.

3. -0.5\*ni \* d\<delta u²\>/dYc - the viscous term. This is nothing more and nothing less than the derivative of the already computed \<delta u²\>.
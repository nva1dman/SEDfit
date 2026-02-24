        program prepmod
c        Program converts original models from the website of
c        Fiorella Castelli:
c  http://wwwuser.oats.inaf.it/castelli/grids/gridp00k2odfnew/fp00k2tab.html
c        to the (log lambda, log (lambda*Flambda/lambdaV*FV)) form
c        The resulting model SEDs also have Teff and log g in the first raw.
c ************************ A.Miroshnichenko  May 2019 **********************
c
        CHARACTER inpmod*30,mod*30,modout*30,modified*30
c ------------------------------------------------------------      
        write(*,*) 'Enter filename with a list of original models'
        read(*,'(a30)') inpmod
        open(1,file=inpmod,status='old')
        write(*,*) 'Enter filename with a list of modified models'
        read(*,'(a30)') modified
        open(2,file=modified,status='old')
 1      read(1,'(a30)',end=2) mod
        read(2,'(a30)',end=2) modout
c ------------------------------------------------------------      
        CALL CONVMOD(mod,modout)
        goto 1
 2      STOP
        close(1)
        close(2)
        END
c ------------------------------------------------------------      

        SUBROUTINE CONVMOD(mod,modout)
c ------------------------------------------------------------      
c     Read in model fluxes from the Castelli website:
c     http://wwwuser.oats.inaf.it/castelli/grids/gridp00k2odfnew/fp00k2tab.html
c     Converts the model fluxes into the Lam*Flam form
c     Interpolates them onto the observed wavelength set
c     and Returns the log(lam), log(lam*Flam/lamV*FlamV) values
c     back to the main module

c     wnm - original model wavelength in nanometers
c     wnu - original model frequency in Hertz
c     fnumod - original model flux in erg/cm^2/s/Hz/ster
c     fnucont - original model continuum flux in erg/cm^2/s/Hz/ster
c     ratio - fnumod/fnucont
c     wlmod - model wavelengths in microns
c     flmod - model fluxes in erg/cm^2/s/micron/ster
c ------------------------------------------------------------
        IMPLICIT REAL*8(a-h,o-z)
        CHARACTER mod*30,modout*30,dummy*80
        REAL*8 wlmod(1221),flmod(1221),flmodn(1221)
c ------------------------------------------------------------
c     Reading a model and converting it into lam(microns),relative flux (Flam)
c ------------------------------------------------------------
        open(3,file=mod,status='old')
        read(3,'(6x,f6.0,10x,f7.5,4x)') teff,grav
          write(*,*) 'Teff = ',teff,'log g = ',grav
          read(3,'(a80)') dummy
          j=1
          iv=1
          flv=0.
        do 10 i=1,1221
           read(3,100) wnm,wnu,fnumod,fnucont,ratio
           if(fnumod.le.1.d-30) goto 10
           wlmod(j)=0.001*wnm
           flmod(j)=4.*3.e14*fnumod/wnm/wnm
           IF(wnm.ge.549.AND.wnm.le.551.) THEN
             flv=flv+flmod(j)
             iv=iv+1
           ENDIF
c           write(4,'(1p,2e12.4)') wlmod(j),flmod(j)
 13        j=j+1
 10     continue
 100    format(9x,f9.2,7x,2e13.6,e13.4,f10.5)
        nmod=j-1
        iv1=iv-1
        flv=flv/iv1
        write(*,*) 'Number of non-zero fluxes in the model =',nmod
        write(*,*) 'Model flux at 0.55 microns =',flv 
c     Integration of the relative non-zero model fluxes multiplied by
c     the dereddened V-band flux of the object for the fractional excess
c     calculation
        do 12 i=1,nmod
          flmodn(i)=wlmod(i)*flmod(i)/flv/0.55
 12     continue
        open(4,file=modout,status='unknown')
        write(4,'(f7.0,f5.2)') teff,grav
        write(4,'(1p,2e13.3)')
     *  (dlog10(wlmod(i)),dlog10(flmodn(i)),i=1,nmod)
        close(4)
        RETURN
        END
        
c ------------------------------------------------------------

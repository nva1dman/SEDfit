        program modphot2
c **************************************************************************
c        Program converts original models from the website of
c        Fiorella Castelli:
c  http://wwwuser.oats.inaf.it/castelli/grids/gridp00k2odfnew/fp00k2tab.html
c        to the (lambda, Flambda/FV) form and
c        produces synthetic photometry using published filter response curves
c        Photometric systems are the following:
c        Kron-Cousins UBVRI, 2MASS JHK, Stroemgren uvb, WISE W1-W4, and IRAS
c        Filenames:
c        inpmod - list of original models
c        phot_out - list of output files with synthetic photometry
c        photl - list of files for synth.photometry in a log form
c        bandpass - list of files with individual bandpasses
c ************************ A.Miroshnichenko  May 2019 **********************
        IMPLICIT none
        CHARACTER inpmod*30,mod_phot*30,phot_out*30,bandpass*30,photl*30
        CHARACTER band*30,modl*30
        CHARACTER orig*30
        INTEGER i,j,nb,nband,nmod
        REAL*8 wlmod(1221),flmod(1221)
        REAL*8 w(2600),s(2600)
        REAL*8 wband(20),wband1(20),flband(20),flband1(20)
        REAL*8 teff,grav
        REAL*8 fluxmean,weff
        COMMON /modorig/ orig
        COMMON /moddat/ wlmod,flmod,teff,grav
c        COMMON /modpar/ weff,fluxmean,w,s,nb
c ------------------------------------------------------------      
        open(1,file='modphot.inp',status='old')
        read(1,'(a30)') inpmod
        read(1,'(a30)') phot_out
        read(1,'(a30)') photl
        read(1,'(a30)') bandpass
        close(1)
        open(2,file=inpmod,status='old')
        open(3,file=phot_out,status='old')
 1      read(2,'(a30)',end=2) orig
          write(*,'(a30)') orig
        read(3,'(a30)',end=2) mod_phot
          write(*,'(a30)') mod_phot
        open(11,file=photl,status='old')
        read(11,'(a30)',end=2) modl        
            j=1
c ------------------------------------------------------------      
        CALL CONVMOD(nmod)
c ------------------------------------------------------------
c     Opening file for the model parameters and synthetic photometry
c ------------------------------------------------------------
c          write(*,*) nmod
        open(4,file=mod_phot,status='unknown')
        write(4,'(f7.0,f5.2)') teff,grav
        write(*,'(f7.0,f5.2)') teff,grav
        open(12,file=modl,status='unknown')
c ------------------------------------------------------------
c     Reading the band passes
c ------------------------------------------------------------
        open(5,file=bandpass,status='old')
 9      read(5,'(a30)',end=10) band
c Reading a bandpass here instead of inside BANDPHOT
        do 11 i=1,2600
          w(i)=0.
          s(i)=0.
 11     continue
        i=1
        open(10,file=band,status='old')
        read(10,*) weff
         write(*,'(a30,f7.3)') band,weff
 12      read(10,*,end=13) w(i),s(i)
        i=i+1
        goto 12
 13     close(10)
        nb=i-1
        CALL BANDPHOT(band,nmod,weff,fluxmean,w,s,nb)
c ------------------------------------------------------------
c    Writing synthetic photometry results into an output file
c ------------------------------------------------------------
        wband(j)=weff
        flband(j)=fluxmean
c        write(*,'(i3,f6.3,e13.4)') j,wband(j),flband(j)
        j=j+1
        goto 9
 10     nband=j-1
c    Normalizing integrated fluxes to that in the V-band
        do 6 j=1,nband
 6      flband1(j)=flband(j)/flband(1)
          write(*,'(f7.4,e13.4)') (wband(j),flband1(j),j=1,nband)
c          PAUSE
c --------------------------------------------------------------
c    Re-ordering observed wavelengths and corresponding fluxes
c    in order of increasing wavelengths
c -----------------------------------------------------------------
          do 7 i=1,nband
            flband(i)=0.
            wband1(i)=wband(i)
 7        continue
          CALL SELEC(wband1,nband)
          do 8 i=1,nband
          do 8 j=1,nband
            if(wband1(i).eq.wband(j)) then
              flband(i)=flband1(j)
              goto 8
            endif
 8       continue
         do 14 j=1,nband
          write(4,'(f7.4,e13.4)') wband1(j),flband(j)
          write(12,'(2f8.3)') dlog10(wband1(j)),
     *    dlog10(wband1(j)*flband(j)/0.545)
 14     continue 
        close(5)
        close(4)
        close(12)
        goto 1
 2      close(2)
        close(3)
        STOP
        END
c ------------------------------------------------------------      
        SUBROUTINE CONVMOD(nmod)
c ------------------------------------------------------------      
c     Read in model fluxes from the Castelli website:
c     http://wwwuser.oats.inaf.it/castelli/grids/gridp00k2odfnew/fp00k2tab.html
c     Converts the model fluxes into the Flam/FlamV form
c
c     wnm - original model wavelength in nanometers
c     wnu - original model frequency in Hertz
c     fnumod - original model flux in erg/cm^2/s/Hz/ster
c     fnucont - original model continuum flux in erg/cm^2/s/Hz/ster
c     ratio - fnumod/fnucont
c     wlmod - model wavelengths in microns
c     flmod - model fluxes in erg/cm^2/s/micron/ster
c ------------------------------------------------------------
        IMPLICIT none
        CHARACTER orig*30
        CHARACTER dummy*80
        INTEGER i,nmod
        REAL*8 wnm,wnu,fnumod,fnucont,ratio
        REAL*8 teff,grav
        REAL*8 wlmod(1221),flmod(1221)
        COMMON /modorig/ orig
        COMMON /moddat/ wlmod,flmod,teff,grav
c ------------------------------------------------------------
c     Reading a model and converting it into lam(microns),relative flux (Flam)
c ------------------------------------------------------------
        do 3 i=1,1221
          wlmod(i)=0.
          flmod(i)=0.
 3      continue
        open(1,file=orig,status='old')
        read(1,'(6x,f6.0,10x,f7.5,4x)') teff,grav
          write(*,*) 'Teff = ',teff,'log g = ',grav
        read(1,'(a80)') dummy
        i=1
 2      read(1,'(9x,f9.2,7x,2e13.6,e13.4,f10.5)',end=1) wnm,wnu,
     *  fnumod,fnucont,ratio
        if(fnumod.le.1.d-30) goto 2
        wlmod(i)=0.001*wnm
        flmod(i)=4.*3.e14*fnumod/wnm/wnm
        i=i+1
        goto 2
 1      close(1)
        nmod=i-1
        RETURN
        END
c ------------------------------------------------------------
        SUBROUTINE BANDPHOT(band,nmod,weff,fluxmean,w,s,nb)
c ------------------------------------------------------------
c    Integrating a model flux with a bandpass
c ------------------------------------------------------------
        IMPLICIT none
        CHARACTER band*30
        INTEGER i,nb,nmod
        REAL*8 cfl,cs,fluxmean,weff
        REAL*8 teff,grav
        REAL*8 w(2600),s(2600)
        REAL*8 flmod(1221),wlmod(1221)
        REAL*8 fb(2600)
        COMMON /moddat/ wlmod,flmod,teff,grav
c        COMMON /modpar/ weff,fluxmean,w,s,nb
c ------------------------------------------------------------
c       Reading a bandpass
c       w(i) - wavelength
c       s(i) - relative transmission
c       nb - number of points in the bandpass
c       weff - effective wavelength of the band
c ------------------------------------------------------------
c      Clearing the bandpass arrays
c ------------------------------------------------------------
c        do 1 i=1,2600
c          w(i)=0.
c          s(i)=0.
c 1     continue
c        i=1
c        open(6,file=band,status='old')
c        read(6,*) weff
c 2      read(6,*,end=3) w(i),s(i)
c          write(*,'(i5,2f8.3)') i,w(i),s(i)
c        i=i+1
c        goto 2
c 3      close(6)
c        nb=i-1
c ------------------------------------------------------------
c  End reading a passband
c ------------------------------------------------------------
c  Interpolation of the model fluxes onto the passband wavelength range
       CALL dlintr(nmod,nb,flmod,fb,wlmod,w,1)
c    Calculation of the mean fluxes in a bandpasses
        cfl=0.
        cs=0.
        do 4 i=2,nb
          cfl=cfl+0.5*(fb(i)*s(i)+fb(i-1)*s(i-1))*(w(i)-w(i-1))
          cs=cs+0.5*(s(i)+s(i-1))*(w(i)-w(i-1))
 4      continue
        fluxmean=cfl/cs
        RETURN
        END
c ------------------------------------------------------------
        SUBROUTINE dlintr(ni,nj,f,f1,d,d1,kase)
c --------------------------------------------------------------
c       Logarithmic interpolation (kase = 1), Linear - kase = 0
c                 Arguments are in logarithmic form
c --------------------------------------------------------------
        REAL*8 d(ni),d1(nj),f(ni),f1(nj)
          kd=0
          if(nj.eq.1) goto 200
          if(d1(2).lt.d1(1)) kd=1
  200     jj=1
  222     if(kd.eq.0) goto 223
          if(d1(jj).lt.d(1)) goto 225
          goto 224
  223     if(d1(jj).gt.d(1)) goto 225
  224     if(kase.eq.0) goto 218
          f1(jj)=dlog10(f(1))+(dlog10(f(2))-dlog10(f(1)))*
     *    (dlog10(d1(jj))-dlog10(d(1)))/(dlog10(d(2))-dlog10(d(1)))
          jj=jj+1
          goto 222
  218     f1(jj)=f(1)+(f(2)-f(1))*
     *    (dlog10(d1(jj))-dlog10(d(1)))/(dlog10(d(2))-dlog10(d(1)))
          jj=jj+1
          goto 222
  225     do 210 ii=2,ni
  212       if(kd.eq.0) goto 216
            if(d1(jj).ge.d(ii).or.d1(jj).lt.d(ni)) goto 215
            goto 210
  216       if(d1(jj).le.d(ii).or.d1(jj).gt.d(ni)) goto 215
            goto 210
  215       x1=dlog10(d(ii-1))
            x2=dlog10(d(ii))
            x3=dlog10(d1(jj))
            if(kase.eq.0) goto 219
            y1=dlog10(f(ii-1))
            y2=dlog10(f(ii))
            goto 220
  219       y1=f(ii-1)
            y2=f(ii)
  220       f1(jj)=y1+(y2-y1)*(x3-x1)/(x2-x1)
            jj=jj+1
            if(jj.gt.nj) goto 213
            goto 212
  210     continue
  213   if(kase.eq.0) goto 214
        do 217 jj=1,nj
  217   f1(jj)=10.**(f1(jj))
  214   return
        end
c --------------------------------------------------------------
         SUBROUTINE SELEC(A,N)
c --------------------------------------------------------------
c     Re-orders two arrays according to increasing values in array A
c --------------------------------------------------------------
        IMPLICIT REAL*8(a-h,o-z)
        REAL*8 A(N)
c --------------------------------------------------------------
         NI=N-1
         DO 1 I=1,NI
         K=I
         X=A(I)
         I1=I+1
         DO 2 J=I1,N
         IF (A(J).GE.X) GOTO 2
         X=A(J)
         K=J
 2       CONTINUE
         A(K)=A(I)
         A(I)=X
 1       CONTINUE
         RETURN
         END
c --------------------------------------------------------------

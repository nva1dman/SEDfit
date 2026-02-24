      program superf2019e
c *********************************************************************
c *   The program makes comparisons between observed and modeled SEDs *
c *  applying different reddenings to the observed one and finds      *
c *  the best fit                                                     *
c *      This version is for a list of objects                        *
c ************************ A.Miroshnichenko  May 2019 *****************
c
c *********************************************************************
c *   Changes: A subroutine ATTACH added to produce output files with *
c *            extensions (e.g., starname.res, starname.dat)          *
c *            translation of VR filter data from the Johnson to      *
c *            Kron-Cousins photometric system                        *
c ************************ A.Miroshnichenko  December 2019 ************
c
c *********************************************************************
c *   LOCAL EDITS (errors only; best-fit Teff/Av ranking preserved):   *
c *   (1) Weights qual() are kept EXACTLY as in the original code      *
c *       (computed from magnitude errors where applicable).          *
c *   (2) After weights are computed, we homogenize ermag() to         *
c *       sigma_lnF = sigma_F/F (dimensionless) for reporting and      *
c *       covariance estimates. For magnitudes: sigma_lnF= sigma_m/1.086*
c *   (3) COVAR2 now uses correlated data covariance induced by the    *
c *       common V-band normalization (full Sigma with off-diagonals). *
c *********************************************************************

        CHARACTER obj*8,modlis*30,model*15,dummy*107,fsys*1
        CHARACTER star*9,spt*2,lumt*3
        CHARACTER nameDat*13,nameObs*13
        REAL*4 m1,mj,mh,mk,ic
        REAL*4 qual(19),wobs2(19),sed(19),sed0(19),dev(19),ermag(19)
        REAL*4 avl(47),av0(47),sedder(19),sedder1(19),av1(19),fmod0(19)
        REAL*4 wlmod(19),flmod(19),wl0(19),sed00(19),fmod1(19),qual0(19)
        REAL*4 ermag0(19)
        REAL*4 fbest(19),eteff0,eavis0,rhoavt
        REAL*4 teff,grav,teff0,grav0,sedv,avis,avis0,sig,sig0
        INTEGER nobs,nobs1,nobs0,nteor,nav,i,j,k
        REAL*4 avmax,stav
        CHARACTER model0*15

c ---------------------------------------------------------------------
        COMMON /magerf/ vj,erv,bv,erb,ub,eru,vr,er1,ri,eri,
     *  by,erby,m1,erm1,c1,erc1,mj,erj,mh,erh,mk,erk,w1,erw1,w2,erw2,
     *  w3,erw3,w4,erw4,td11,ertd11,td12,ertd12,td13,ertd13,td14,ertd14
        COMMON /flx/ sed,qual,wobs2,ermag,fluxv,nobs
        COMMON /names/ nameObs,fsys
c ---------------------------------------------------------------------
        data avl/0.1,0.105,0.111,0.118,0.125,0.139,0.149,0.16,0.17,
     *           0.18,0.19,0.2,0.219,0.23,0.24,0.25,0.274,0.344,0.4,
     *           0.44,0.545,0.7,0.9,1.25,1.65,2.2,3.5,5,7,8,8.5,9,9.5,
     *           10,10.4,11,11.5,12,12.5,13,15,18,20,25,60,100,3600/
        data av0/4.65,4.16,3.73,3.4,3.11,2.74,2.63,2.62,2.54,2.5,2.58,
     *           2.78,3.01,3.12,2.86,2.35,2.0,1.58,1.42,1.323,1.0,.748,
     *           .484,.281,.16,.123,.052,.025,.012,.02,.043,.05,.06,
     *           .057,.052,.042,.033,.026,.021,.019,.016,.024,.018,
     *           .012,.002,.0006,1.e-10/
c ---------------------------------------------------------------------
c   A file named 'superf2019e.inp' contains the following information:
c   ---- filename for a list of objects,sp.types, filter system (Johnson or
c        Kron-Cousins) for the R and I filter, and photometry
c        Input file with a list of objects is formatted, photometric
c        data entered in the same order. If there is no datapoint at
c        a certain wavelength, it is shown as '-9.99' or '-9.99e-19'.
c        Photometric errors follow each datapoint.
c   ---- filename for a list of model spectral energy distributions.
c        These SEDs are prepared by a special program 'prepmod.for'.
c   ---- number of wavelengths (including those with no data points
c        for some objects) - nobs
c   ---- The maximum interstellar extinction (avmax) for the fitting
c        process and increment on Av (stav)
c ----------------------------------------------------------------------
        open(1,file='superf2019e.inp',status='old')
        read(1,'(a8)') obj
        read(1,'(a30)') modlis
        read(1,*) nobs,avmax,stav
        close(1)

c     number of Av steps
        nav=avmax/stav+1

c ----------------------------------------------------------------------
c     Open a file for the fitting results
c ----------------------------------------------------------------------
        open(9,file='sedfit.res',status='unknown')
        write(9,20)
 20     format(1x,'Object',6x,'Sigma',5x,'Teff',2x,'log g',2x,'Av',
     *  3x,'eTeff',2x,'eAv',2x,'rho')

c ------------------------------------------------------------------
c     Open file with the objects' information
c ------------------------------------------------------------------
        open(2,file=obj,status='old')
        read(2,'(a107)') dummy

 24     read(2,30,end=25) star,spt,lumt,fsys,vj,erv,bv,erb,ub,eru,vr,
     *  er1,ri,eri,by,erby,m1,erm1,c1,erc1,mj,erj,mh,erh,mk,erk,w1,erw1,
     *  w2,erw2,w3,erw3,w4,erw4,td11,ertd11,td12,ertd12,td13,ertd13,
     *  td14,ertd14
 30     format(a9,1x,a2,a3,1x,a1,30f6.2,4(e10.2,e9.2))

c        CHECKING input
        write(*,'(a9,1x,a2,1x,a3,1x,a1)') star,spt,lumt,fsys
        write(*,'(30f6.2,4(e10.2,e9.2))') vj,erv,bv,erb,ub,eru,vr,er1,
     *  ri,eri,by,erby,m1,erm1,c1,erc1,mj,erj,mh,erh,mk,erk,w1,erw1,w2,
     *  erw2,w3,erw3,w4,erw4,td11,ertd11,td12,ertd12,td13,ertd13,td14,
     *  ertd14

c       Attaching extensions to output files
        CALL ATTACH(star,'.dat',nameDat)
        CALL ATTACH(star,'.obs',nameObs)
        write(*,'(2(1x,a13))') nameDat,nameObs

c ------------------------------------------------------------------
        CALL COMPOS(nobs1)
c ------------------------------------------------------------------
c       Returned by COMPOS:
c         wobs2(nobs1), sed(nobs1), qual(nobs1), ermag(nobs1), fluxv
c       NOTE: qual() kept as original weights; ermag() is sigma_lnF (dimensionless)
c ------------------------------------------------------------------

c ------------------------------------------------------------------
c     Reading a model list containing model filenames
c ------------------------------------------------------------------
        sig0=1.e9
        open(3,file=modlis,status='old')
 4      read(3,'(a15)',end=5) model

c --- read only models with log g = 2.0 or 2.5 (encoded in filename: g20, g25)
        IF(INDEX(model,'g20').EQ.0 .AND. INDEX(model,'g25').EQ.0) GOTO 4

c --- read model
        j=1
        open(4,file=model,status='old')
        read(4,*) teff,grav
 1      read(4,*,end=2) wlmod(j),flmod(j)
        j=j+1
        goto 1
 2      close(4)
        nteor=j-1

c ------------------------------------------------------------------
c    Match model points to available observational wavelengths
c ------------------------------------------------------------------
        k=1
        do 3 i=1,nobs1
          do 3 j=1,nteor
            if(wobs2(i).eq.wlmod(j)) then
              wl0(k)=wlmod(j)
              sed00(k)=sed(i)
              fmod0(k)=flmod(j)
              qual0(k)=qual(i)
              ermag0(k)=ermag(i)
              k=k+1
              goto 3
            endif
 3      continue
        nobs0=k-1

c ------------------------------------------------------------------
c    Interpolate extinction law to observed wavelengths
c ------------------------------------------------------------------
        do 6 i=1,nobs0
 6      av1(i)=0.
        call dlintr(47,nobs0,av0,av1,avl,wl0,1)

c ------------------------------------------------------------------
c       Loop over Av
c ------------------------------------------------------------------
        do 10 j=1,nav
          avis=(j-1)*stav

          do 7 i=1,nobs0
            sedder(i)=sed00(i)*10.**(0.4*avis*av1(i))
            if(wl0(i).eq.0.545) sedv=sedder(i)
 7        continue

c --- normalize to V band
          do 12 i=1,nobs0
 12       sedder1(i)=sedder(i)/sedv

c --- weighted scatter metric (ranking), unchanged
          sig=0.
          do 8 i=1,nobs0
            dev(i)=(1.-sedder1(i)/fmod0(i))
            sig=sig+dev(i)*dev(i)*qual0(i)
 8        continue
          sig=sqrt(sig/(nobs0-1))

          IF(sig.lt.sig0) THEN
            sig0=sig
            avis0=avis
            teff0=teff
            grav0=grav
            model0=model
            do 9 i=1,nobs0
              sed0(i)=sedder1(i)
              fbest(i)=fmod0(i)
 9          continue
          ENDIF
 10     continue

c --- next model
        goto 4

 5      close(3)

c ------------------------------------------------------------------
c     Estimating uncertainties of Teff and Av via covariance matrix
c     (correlated errors due to V normalization; uses ermag0 = sigma_lnF)
c ------------------------------------------------------------------
        eteff0=-9.
        eavis0=-9.
        rhoavt=0.
        CALL COVAR2(modlis,nobs0,wl0,sed0,fbest,qual0,ermag0,av1,
     *  avis0,teff0,grav0,eteff0,eavis0,rhoavt)

        write(9,31) star,sig0,teff0,grav0,avis0,eteff0,
     *  eavis0,rhoavt
        write(*,31) star,sig0,teff0,grav0,avis0,eteff0,
     *  eavis0,rhoavt
 31     format(a9,1x,e12.3,1x,f7.0,1x,f5.2,1x,f5.2,
     *  1x,f7.0,1x,f5.3,1x,f6.3)

c ------------------------------------------------------------------
c      Writing info about the best dereddened SED
c      third column: sigma_lnF (dimensionless)
c ------------------------------------------------------------------
        open(10,file=nameDat,status='unknown')
        do 11 i=1,nobs0
          write(10,'(3f9.3)') alog10(wl0(i)),
     *    alog10(wl0(i)*sed0(i)/0.545),ermag0(i)
 11     continue
        close(10)

        goto 24

 25     close(2)
        close(9)
        stop
        end


c ------------------------------------------------------------------
        SUBROUTINE COMPOS(nobs1)
c ------------------------------------------------------------------
c       Subroutine produces a set of fluxes in ergs/cm^2/s/cm from
c       the original set of magnitudes and fluxes in various units
c
c       IMPORTANT (error handling):
c         qual() is kept as in the original code (for ranking).
c         After qual() is computed, ermag() is converted to
c         sigma_lnF = sigma_F/F for reporting and covariance use.
c ------------------------------------------------------------------
        CHARACTER nameObs*13,fsys*1
        REAL*4 amag(19),ermag(19),qual(19),sed(19),qual1(19),sed1(19)
        REAL*4 wobs(19),wobs1(19),zermag(15),wobs2(19),ermag1(19)
        REAL*4 m1,mj,mh,mk,ic
        INTEGER nobs1,i,j
        COMMON /magerf/ vj,erv,bv,erb,ub,eru,vr,er1,ri,eri,
     *  by,erby,m1,erm1,c1,erc1,mj,erj,mh,erh,mk,erk,w1,erw1,w2,erw2,
     *  w3,erw3,w4,erw4,td11,ertd11,td12,ertd12,td13,ertd13,td14,ertd14
        COMMON /flx/ sed,qual,wobs2,ermag,fluxv,nobs
        COMMON /names/ nameObs,fsys
c ------------------------------------------------------------------
        DATA wobs/0.366,0.438,0.545,0.641,0.798,0.352,0.410,0.4688,1.25,
     *             1.62,2.17,3.353,4.603,11.561,22.088,0.274,0.2365,
     *             0.1965,0.1565/
        DATA zermag/4.175e-1,6.32e-1,3.631e-1,2.177e-1,1.126e-1,1.172,
     *              8.691e-1,5.974e-1,3.147e-2,1.138e-2,3.961e-3,
     *              7.94e-4,2.42e-4,6.48e-6,5.086e-7/
c ------------------------------------------------------------------
        amin=-5.0

c --- color indices -> magnitudes
        bj=vj+bv
        uj=bj+ub

c  Translating from Johnson to Kron-Cousins system if fsys = J
        IF(fsys.eq.'J') THEN
         rc=vj-0.73*vr+0.024
         ic=rc-0.845*ri-0.034
        ENDIF
        IF(fsys.eq.'C') THEN
         rc=vj-vr
         ic=rc-ri
        ENDIF
        IF(fsys.eq.'N') THEN
         rc=-9.99
         ic=-9.99
        ENDIF

        bs=vj+by
        us=vj+c1+m1+by
        vs=bs+m1+by

c --- magnitudes array
          amag(1)=uj
          amag(2)=bj
          amag(3)=vj
          amag(4)=rc
          amag(5)=ic
          amag(6)=us
          amag(7)=vs
          amag(8)=bs
          amag(9)=mj
          amag(10)=mh
          amag(11)=mk
          amag(12)=w1
          amag(13)=w2
          amag(14)=w3
          amag(15)=w4
          amag(16)=td11
          amag(17)=td12
          amag(18)=td13
          amag(19)=td14

c ------------------------------------------------------------------
c       Assigning the uncertainties of the apparent magnitudes to an array
c       (original logic)
c ------------------------------------------------------------------
          IF(ub.lt.amin) THEN
             ermag(1)=10.0
          ELSE
             ermag(1)=sqrt(eru*eru+erb*erb)
          ENDIF

          IF(bv.lt.amin) THEN
             ermag(2)=10.0
          ELSE
             ermag(2)=sqrt(erb*erb+erv*erv)
          ENDIF

          IF(vj.lt.amin) THEN
             ermag(3)=10.0
          ELSE
             ermag(3)=erv
          ENDIF

          IF(vr.lt.amin) THEN
             ermag(4)=10.0
          ELSE
             ermag(4)=er1
          ENDIF

          IF(ri.lt.amin) THEN
             ermag(5)=10.0
          ELSE
             ermag(5)=eri
          ENDIF

          IF(by.lt.amin) THEN
             ermag(6)=10.0
          ELSE
             ermag(6)=sqrt(erc1*erc1+erm1*erm1+erby*erby+erv*erv)
          ENDIF

          IF(m1.lt.amin) THEN
             ermag(7)=10.0
          ELSE
             ermag(7)=sqrt(erm1*erm1+erv*erv)
          ENDIF

          IF(c1.lt.amin) THEN
             ermag(8)=10.0
          ELSE
             ermag(8)=sqrt(erby*erby+erv*erv)
          ENDIF

          IF(amag(9).lt.amin) THEN
             ermag(9)=10.0
          ELSE
             ermag(9)=erj
          ENDIF

          IF(amag(10).lt.amin) THEN
             ermag(10)=10.0
          ELSE
             ermag(10)=erh
          ENDIF

          IF(amag(11).lt.amin) THEN
             ermag(11)=10.0
          ELSE
             ermag(11)=erk
          ENDIF

          IF(amag(12).lt.amin) THEN
             ermag(12)=10.0
          ELSE
             ermag(12)=erw1
          ENDIF

          IF(amag(13).lt.amin) THEN
             ermag(13)=10.0
          ELSE
             ermag(13)=erw2
          ENDIF

          IF(amag(14).lt.amin) THEN
             ermag(14)=10.0
          ELSE
             ermag(14)=erw3
          ENDIF

          IF(amag(15).lt.amin) THEN
             ermag(15)=10.0
          ELSE
             ermag(15)=erw4
          ENDIF

c --- TD-1: store relative errors (sigma_F/F) as before
          IF(amag(16).le.0.) THEN
             ermag(16)=10.0
          ELSE
             ermag(16)=ertd11/amag(16)
          ENDIF
          IF(amag(17).le.0.) THEN
             ermag(17)=10.0
          ELSE
             ermag(17)=ertd12/amag(17)
          ENDIF
          IF(amag(18).le.0.) THEN
             ermag(18)=10.0
          ELSE
             ermag(18)=ertd13/amag(18)
          ENDIF
          IF(amag(19).le.0.) THEN
             ermag(19)=10.0
          ELSE
             ermag(19)=ertd14/amag(19)
          ENDIF

c ------------------------------------------------------------------
c       Creating an array of statistical weights - as in original code
c ------------------------------------------------------------------
          do 1 j=1,nobs
              qual(j)=1.e-4/ermag(j)/ermag(j)
 1        continue

c ------------------------------------------------------------------
c       Error homogenization (for covariance/reporting only):
c       magnitude errors -> sigma_lnF = sigma_m / 1.086
c       UV already relative.
c ------------------------------------------------------------------
          do 11 j=1,15
            if(ermag(j).lt.10.0) ermag(j)=ermag(j)/1.086
 11       continue

c ------------------------------------------------------------------
c       Converting magnitudes into fluxes using zero-magnitudes
c       Fluxes are in ergs/cm^2/s/cm
c ------------------------------------------------------------------
          DO 2 j=1,nobs
            IF(qual(j).eq.1.e-6) THEN
              sed(j)=0.
              goto 2
            ENDIF
            IF(j.le.15) THEN
              sed(j)=zermag(j)*10.**(-0.4*amag(j))
              goto 2
            ENDIF
            IF(j.gt.15) THEN
              sed(j)=1.e8*amag(j)
              goto 2
            ENDIF
 2        CONTINUE
          fluxv=sed(3)

c -----------------------------------------------------------------
c    Re-ordering observed wavelengths and corresponding fluxes
c -----------------------------------------------------------------
          do 3 i=1,nobs
            wobs1(i)=wobs(i)
 3        continue
          CALL SELEC(wobs1,nobs)

          do 4 i=1,nobs
          do 4 j=1,nobs
            if(wobs1(i).eq.wobs(j)) then
              sed1(i)=sed(j)
              qual1(i)=qual(j)
              ermag1(i)=ermag(j)
              goto 4
            endif
 4        continue

c -----------------------------------------------------------------
c          Removing wavelengths, fluxes, and uncertainties
c          at which there are no data points
c -----------------------------------------------------------------
          do 5 i=1,nobs
            wobs2(i)=0.
            sed(i)=0.
            qual(i)=0.
            ermag(i)=0.
 5        continue
          j=1
          do 6 i=1,nobs
            if(qual1(i).ne.1.e-6) then
              wobs2(j)=wobs1(i)
              sed(j)=sed1(i)
              qual(j)=qual1(i)
              ermag(j)=ermag1(i)
              j=j+1
            ENDIF
 6        continue
          nobs1=j-1

c   Writing out the observed SED relative to the V-band flux
           open(11,file=nameObs,status='unknown')
           do 55 i=1,nobs1
             write(11,'(2e12.3)') alog10(wobs2(i)),
     *       alog10(wobs2(i)*sed(i)/0.545/fluxv)
 55        continue
           close(11)

          RETURN
          END


c --------------------------------------------------------------
        FUNCTION TR(AX,BX,NX)
c --------------------------------------------------------------
        REAL*4 AX(NX),BX(NX)
        TR=0.
        DO 320 IX=2,NX
  320   TR=TR+(BX(IX)+BX(IX-1))*(AX(IX)-AX(IX-1))/2.
        RETURN
        END


c --------------------------------------------------------------
        subroutine dlintr(ni,nj,f,f1,d,d1,kase)
c --------------------------------------------------------------
c       Logarithmic interpolation (kase = 1), Linear - kase = 0
c                 Arguments are in logarithmic form
c --------------------------------------------------------------
        REAL*4 d(ni),d1(nj),f(ni),f1(nj)
          kd=0
          if(nj.eq.1) goto 200
          if(d1(2).lt.d1(1)) kd=1
  200     jj=1
  222     if(kd.eq.0) goto 223
          if(d1(jj).lt.d(1)) goto 225
          goto 224
  223     if(d1(jj).gt.d(1)) goto 225
  224     if(kase.eq.0) goto 218
          f1(jj)=alog10(f(1))+(alog10(f(2))-alog10(f(1)))*
     *    (alog10(d1(jj))-alog10(d(1)))/(alog10(d(2))-alog10(d(1)))
          jj=jj+1
          goto 222
  218     f1(jj)=f(1)+(f(2)-f(1))*
     *    (alog10(d1(jj))-alog10(d(1)))/(alog10(d(2))-alog10(d(1)))
          jj=jj+1
          goto 222
  225     do 210 ii=2,ni
  212       if(kd.eq.0) goto 216
            if(d1(jj).ge.d(ii).or.d1(jj).lt.d(ni)) goto 215
            goto 210
  216       if(d1(jj).le.d(ii).or.d1(jj).gt.d(ni)) goto 215
            goto 210
  215       x1=alog10(d(ii-1))
            x2=alog10(d(ii))
            x3=alog10(d1(jj))
            if(kase.eq.0) goto 219
            y1=alog10(f(ii-1))
            y2=alog10(f(ii))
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
c     Re-orders array A according to increasing values in array A
c --------------------------------------------------------------
        IMPLICIT REAL*8(a-h,o-z)
        REAL*4 A(N)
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


c **********************************************************************
      SUBROUTINE ATTACH(root,string4,name)
c ======================================================================
c This subroutine takes string 'root', trims off any blanks and attaches
c 'string4' to its end, producing new string 'name'.   [Zeljko Ivezic, Oct. 1996]
c ======================================================================
      IMPLICIT none
      INTEGER i, n1, n2
      CHARACTER*1 ch4(4), chroot(9)
      CHARACTER*4 string4
      CHARACTER*9 root
      CHARACTER*13 name
      DO i = 1, 4
        ch4(i) = string4(i:i)
      END DO
      DO i = 1, 9
        chroot(i) = root(i:i)
      END DO
      n1 = 0
      DO WHILE (chroot(n1+1).EQ.' '.AND.n1.LT.9)
        n1 = n1 + 1
      END DO
      n2 = n1
      DO WHILE
     & (chroot(n2+1).NE.' '.AND.n2.LT.9.AND.chroot(n2+1).NE.'%')
        n2 = n2 + 1
      END DO
      DO i = 1, n2-n1
        name(i:i) = chroot(n1+i)
      END DO
      DO i = n2-n1+1, n2-n1+4
        name(i:i) = ch4(i-n2+n1)
      END DO
      IF (n2-n1+4.LT.13) THEN
        DO i = n2-n1+5, 13
          name(i:i) = ' '
        END DO
      END IF
      RETURN
      END


c **********************************************************************
c  Covariance-matrix uncertainties for Av and Teff with correlated data
c  induced by V-band normalization.
c
c  Inputs:
c    sed0(i)  - best-fit dereddened, V-normalized observed shape S_obs
c    fbest(i) - best-fit model shape S_mod at same wavelengths
c    ermag0(i)- sigma_lnF = sigma_F/F (dimensionless) for each point
c    av1(i)   - k(lambda)=A_lambda/A_V at each wavelength
c
c  We work in log space:
c    Delta_i = ln( sed0(i)/fbest(i) )
c  and use covariance (excluding V point):
c    C = diag(sigma_i^2) + sigma_V^2 * 11^T
c **********************************************************************
      SUBROUTINE COVAR2(modlis,nobs0,wl0,sed0,fbest,qual0,ermag0,av1,
     * avis0,teff0,grav0,eteff,eav,rho)
      IMPLICIT NONE
      INTEGER nobs0,i,iv,ndof
      CHARACTER*30 modlis
      REAL*4 wl0(19),sed0(19),fbest(19),qual0(19),ermag0(19),av1(19)
      REAL*4 avis0,teff0,grav0,eteff,eav,rho
      CHARACTER*15 filelo,filehi
      REAL*4 tlo,thi
      REAL*4 flo(19),fhi(19)
      REAL*8 ln10,chi2,s2,det,inv11,inv22,inv12,c11,c22,c12
      REAL*8 a11,a22,a12
      REAL*8 avv,dist,mind
      LOGICAL haslo,hashi

c --- correlated inverse helper arrays (max 18 points) ---
      INTEGER nvec, ii
      INTEGER idx(19)
      REAL*8 sig(19), invD(19), vDel(19), jA(19), jT(19)
      REAL*8 sigV2, alpha, denom, sumInvD, tmp, bDel, bA, bT
      REAL*8 cIDel(19), cIjA(19), cIjT(19)
      REAL*8 dm

      PARAMETER (ln10=2.302585092994046D0)

c --- find V-band point (closest to 0.545 um) ---
      iv=1
      mind=1.D30
      DO i=1,nobs0
        dist=DABS(DBLE(wl0(i))-0.545D0)
        IF(dist.LT.mind) THEN
          mind=dist
          iv=i
        ENDIF
      END DO
      avv=DBLE(av1(iv))

c --- find neighbour models around teff0 at grav0 ---
      CALL FIND_NEIGH(modlis,teff0,grav0,filelo,tlo,filehi,thi)
      haslo = (tlo.GT.0.)
      hashi = (thi.GT.0.)
      IF(haslo) CALL READMODELWL(filelo,nobs0,wl0,flo)
      IF(hashi) CALL READMODELWL(filehi,nobs0,wl0,fhi)

c --- build list excluding V and invalid points ---
      nvec=0
      DO i=1,nobs0
        IF(i.EQ.iv) GOTO 901
        IF(fbest(i).LE.0.) GOTO 901
        IF(sed0(i).LE.0.)  GOTO 901
        IF(ermag0(i).LE.0.) GOTO 901
        nvec=nvec+1
        idx(nvec)=i
 901    CONTINUE
      END DO

      ndof = nvec - 2
      IF(ndof.LE.0) THEN
        eteff=-9.
        eav  =-9.
        rho  = 0.
        RETURN
      ENDIF

c --- sigma_V^2 in lnF space ---
      sigV2 = DBLE(ermag0(iv))*DBLE(ermag0(iv))
      alpha = sigV2

c --- diagonal variances (excluding V) ---
      DO i=1,nvec
        ii = idx(i)
        sig(i)  = DBLE(ermag0(ii))*DBLE(ermag0(ii))
        invD(i) = 1.D0/sig(i)
      END DO

      sumInvD=0.D0
      DO i=1,nvec
        sumInvD = sumInvD + invD(i)
      END DO
      denom = 1.D0 + alpha*sumInvD

c --- build Delta and Jacobian columns ---
      DO i=1,nvec
        ii = idx(i)

c   Delta = ln(sed0/fbest)
        vDel(i) = DLOG( DBLE(sed0(ii))/DBLE(fbest(ii)) )

c   dDelta/dAv = ln10*0.4*(k_i - k_V)
        jA(i) = ln10*0.4D0*( DBLE(av1(ii)) - avv )

c   dDelta/dTeff = - d ln fbest / dTeff = -(1/fbest)*dm
        dm = 0.D0
        IF(haslo.AND.hashi) THEN
          dm = (DBLE(fhi(ii))-DBLE(flo(ii))) /
     *         (DBLE(thi)-DBLE(tlo))
        ELSE IF(haslo) THEN
          dm = (DBLE(fbest(ii))-DBLE(flo(ii))) /
     *         (DBLE(teff0)-DBLE(tlo))
        ELSE IF(hashi) THEN
          dm = (DBLE(fhi(ii))-DBLE(fbest(ii))) /
     *         (DBLE(thi)-DBLE(teff0))
        ENDIF

        IF(DBLE(fbest(ii)).NE.0.D0) THEN
          jT(i) = - dm / DBLE(fbest(ii))
        ELSE
          jT(i) = 0.D0
        ENDIF
      END DO

c --- Apply C^{-1} via ShermanMorrison to vectors ---
c   For Delta:
      tmp=0.D0
      DO i=1,nvec
        tmp = tmp + invD(i)*vDel(i)
      END DO
      bDel = tmp
      DO i=1,nvec
        cIDel(i) = invD(i)*vDel(i) - alpha*invD(i)*bDel/denom
      END DO

c   For jA:
      tmp=0.D0
      DO i=1,nvec
        tmp = tmp + invD(i)*jA(i)
      END DO
      bA = tmp
      DO i=1,nvec
        cIjA(i) = invD(i)*jA(i) - alpha*invD(i)*bA/denom
      END DO

c   For jT:
      tmp=0.D0
      DO i=1,nvec
        tmp = tmp + invD(i)*jT(i)
      END DO
      bT = tmp
      DO i=1,nvec
        cIjT(i) = invD(i)*jT(i) - alpha*invD(i)*bT/denom
      END DO

c --- compute Q and J^T C^{-1} J ---
      chi2=0.D0
      a11=0.D0
      a22=0.D0
      a12=0.D0

      DO i=1,nvec
        chi2 = chi2 + vDel(i)*cIDel(i)
        a11  = a11  + jA(i)*cIjA(i)
        a22  = a22  + jT(i)*cIjT(i)
        a12  = a12  + jA(i)*cIjT(i)
      END DO

      s2 = chi2 / DBLE(ndof)

      det = a11*a22 - a12*a12
      IF(det.LE.0.D0) THEN
        eteff=-9.
        eav  =-9.
        rho  = 0.
        RETURN
      ENDIF

      inv11 =  a22/det
      inv22 =  a11/det
      inv12 = -a12/det

      c11 = inv11*s2
      c22 = inv22*s2
      c12 = inv12*s2

      eav   = SNGL(DSQRT(DMAX1(c11,0.D0)))
      eteff = SNGL(DSQRT(DMAX1(c22,0.D0)))
      IF(eav.GT.0..AND.eteff.GT.0.) THEN
        rho = SNGL(c12/(DSQRT(c11*c22)))
      ELSE
        rho = 0.
      ENDIF

      RETURN
      END


c **********************************************************************
      SUBROUTINE FIND_NEIGH(modlis,teff0,grav0,filelo,tlo,filehi,thi)
c ----------------------------------------------------------------------
c  Finds nearest Teff below and above teff0 among models with grav=grav0
c ----------------------------------------------------------------------
      IMPLICIT NONE
      CHARACTER*30 modlis
      CHARACTER*15 model,filelo,filehi
      REAL*4 teff0,grav0,teff,grav,tlo,thi
      REAL*4 dgrav

      filelo=' '
      filehi=' '
      tlo=-1.
      thi=-1.

      open(33,file=modlis,status='old')
 10   read(33,'(a15)',end=20) model
      open(34,file=model,status='old')
      read(34,*,end=15) teff,grav
 15   close(34)

      dgrav = ABS(grav-grav0)
      IF(dgrav.LT.1.e-3) THEN
        IF(teff.LT.teff0) THEN
          IF(tlo.LT.0..OR.teff.GT.tlo) THEN
            tlo=teff
            filelo=model
          ENDIF
        ENDIF
        IF(teff.GT.teff0) THEN
          IF(thi.LT.0..OR.teff.LT.thi) THEN
            thi=teff
            filehi=model
          ENDIF
        ENDIF
      ENDIF

      goto 10
 20   close(33)
      RETURN
      END


c **********************************************************************
      SUBROUTINE READMODELWL(model,nobs0,wl0,fout)
c ----------------------------------------------------------------------
c  Reads model SED and returns fluxes at wavelengths wl0(1:nobs0)
c ----------------------------------------------------------------------
      IMPLICIT NONE
      CHARACTER*15 model
      INTEGER nobs0,i,j,nteor
      REAL*4 wl0(19),fout(19)
      REAL*4 wlmod(19),flmod(19),teff,grav

      DO i=1,nobs0
        fout(i)=0.
      END DO

      open(40,file=model,status='old')
      read(40,*) teff,grav
      j=1
 1    read(40,*,end=2) wlmod(j),flmod(j)
      j=j+1
      goto 1
 2    close(40)
      nteor=j-1

      DO i=1,nobs0
        DO j=1,nteor
          IF(wl0(i).EQ.wlmod(j)) THEN
            fout(i)=flmod(j)
            goto 3
          ENDIF
        END DO
 3      CONTINUE
      END DO

      RETURN
      END

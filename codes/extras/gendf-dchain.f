      dimension iatom(100),imass(100),nucl(100),rnucl(100)
      dimension imt3(100),imt10(100),en(3000),no3(100)
      dimension cs3(100,0:3000),cs10(100,30,0:3000),no10(30,100)
      dimension nom(30) 
      character*3 creact(100)
      character*1 c1
      character*6 nuclei
      character*2 atom(100),metag(4),metap(3)
      data metag/'G ','M1','M2','M3'/
      data metap/'  ','M1','M2'/
      data atom/'H ','HE','LI','BE','B ',
     1 'C ','N ','O ','F ','NE',
     2 'NA','MG','AL','SI','P ',
     3 'S ','CL','AR','K ','CA',
     4 'SC','TI','V ','CR','MN',
     5 'FE','CO','NI','CU','ZN',
     6 'GA','GE','AS','SE','BR',
     7 'KR','RB','SR','Y ','ZR',
     8 'NB','MO','TC','RU','RH',
     9 'PD','AG','CD','IN','SN',
     a 'SB','TE','I ','XE','CS',
     1 'BA','LA','CE','PR','ND',
     2 'PM','SM','EU','GD','TB',
     3 'DY','HO','ER','TM','YB',
     4 'LU','HF','TA','W ','RE',
     5 'OS','IR','PT','AU','HG',
     6 'TL','PB','BI','PO','AT',
     7 'RN','FR','RA','AC','TH',
     8 'PA','U ','NP','PU','AM',
     9 'CM','BK','CF','ES','FM'/
      character*3 react(200)
      nog=1968
      react(4)='N  '
      react(16)='2N '
      react(17)='3N '
      react(18)='FIS'
      react(22)='NA '
      react(23)='N3A'
      react(24)='2NA'
      react(25)='3NA'
      react(28)='NP '
      react(29)='N2A'
      react(30)='2N2'
      react(32)='ND '
      react(33)='NT '
      react(37)='4N '
      react(41)='2NP'
      react(42)='3NP'
      react(44)='N2P'
      react(45)='NPA'
      react(102)='G  '
      react(103)='P  '
      react(104)='D  '
      react(105)='T  '
      react(106)='HE3'
      react(107)='A  '
      react(108)='2A '
      react(109)='3A '
      react(111)='2P '
      react(112)='PA '
      react(113)='T2A'
      react(114)='D2A'
      react(115)='PD '
      react(116)='PT '
      react(117)='DA '
      read(50,1000) c1
 1000 format(a1)
      read(50,1100) rnucli
 1100 format(f11.4)
      read(50,1110) meta
 1110 format(33x,10x,i1)
      nucli=int(rnucli)
      natom=nucli/1000
      if (natom.lt.10) write(nuclei,'(''0'',i4,i1)') nucli,meta
      if (natom.ge.10) write(nuclei,'(i5,i1)') nucli,meta
      mass=mod(nucli,1000)
      read(50,1000) c1
      read(50,1200) tmpr,iskip,noreac
 1200 format(f8.3,41x,i6,5x,i6)
      do i=1,iskip
      read(50,1000) c1
      enddo
      ifile3=0
      ifil10=0
      do i=1,noreac
      read(50,1300) ifile,imt
 1300 format(30x,i3,7x,i4)
      if (ifile.eq.3) then
c       if (imt.eq.4) go to 10
        ifile3=ifile3+1
        imt3(ifile3)=imt
   10 endif
      if (ifile.eq.10) then
        ifil10=ifil10+1
        imt10(ifil10)=imt
      endif
      enddo
      do i=1,ifile3
      do j=0,nog
      cs3(i,j)=0.0
      enddo
      enddo
      do i=1,ifil10
      do j=0,nog
      do k=1,10
      cs10(i,k,j)=0.0
      enddo
      enddo
      enddo
      do i=1,ifile3
  100 read(50,1400) ifile,imt
 1400 format(66x,4x,i2,i3,2x,i3)
      if ((ifile.eq.3).and.(imt.eq.imt3(i))) goto 105
      goto 100
  105 read(50,1500) no3(i)
      no3(i)=no3(i)-1
 1500 format(55x,7x,i4)
      read(50,1000) c1
      read(50,1600) (cs3(i,j),j=no3(i),0,-1)
 1600 format(3(11x,e11.5))
      enddo
      do i=1,ifile3
  110 read(50,1400) ifile,imt
      if ((ifile.eq.8).and.(imt.eq.imt3(i))) goto 115
      goto 110
  115 read(50,1100) rnucl(i)
      nucl(i)=int(rnucl(i))
      iatom(i)=nucl(i)/1000
      imass(i)=mod(nucl(i),1000)
      enddo
      do i=1,ifil10
  120 read(50,1400) ifile,imt
      if ((ifile.eq.10).and.(imt.eq.imt10(i))) goto 125
      goto 120
  125 backspace (50)
      read(50,1510) nom(i)
 1510 format(44x,9x,i2)
      do k=1,nom(i)
      read(50,1520) no10(k,i)
      no10(k,i)=no10(k,i)-1
 1520 format(55x,7x,i4)
      read(50,1000) c1
      read(50,1600) (cs10(i,k,j),j=no10(k,i),0,-1)
      enddo
      enddo
     c 
      do i=1,ifile3
      do j=1,ifil10
      if (imt10(j).eq.imt3(i)) goto 300
      enddo
      if (no3(i).eq.nog) then
        if (imt3(i).ne.18) write(60,2000) nucli,meta,imt3(i),no3(i),
     1   atom(natom),mass,metap(meta+1),react(imt3(i)),atom(iatom(i)),
     2   imass(i)
 2000   format(i6,i1,i4,'0',i5,3x,a2,i3,a2,'(N,',a3,')',a2,i3,15x,
     1   '1.0000E+00*')
        if (imt3(i).eq.18) write(60,2010) nucli,meta,imt3(i),no3(i),
     1   atom(natom),mass,metap(meta+1),react(imt3(i))
 2010   format(i6,i1,i4,'0',i5,3x,a2,i3,a2,'(N,',a3,')',20x,
     1   '1.0000E+00*')
        write(60,2100)
 2100   format(' JENDL-AD-2017  ECCO-1968 GROUP',/)
        write(60,2200) (cs3(i,j),j=1,no3(i))
 2200   format(1p6e12.5)
      else
        write(60,2000) nucli,meta,imt3(i),no3(i)+1,
     1   atom(natom),mass,metap(meta+1),react(imt3(i)),atom(iatom(i)),
     2   imass(i)
        write(60,2100)
        write(60,2200) (cs3(i,j),j=1,no3(i)),0.0
      endif
      go to 400
c
  300 iflg10=j
      do k=1,nom(iflg10)
      if (no10(k,i).eq.nog) then
        if (imt3(i).eq.4) write(60,2300) nucli,meta,imt3(i),k,
     1   no10(k,iflg10),atom(natom),mass,metap(meta+1),react(imt3(i)),
     2   atom(iatom(i)),imass(i),metag(k+1)
        if (imt3(i).ne.4) write(60,2300) 
     1   nucli,meta,imt3(i),k-1,
     2   no10(k,iflg10),atom(natom),mass,metap(meta+1),react(imt3(i)),
     3   atom(iatom(i)),imass(i),metag(k)
 2300   format(i6,i1,i4,i1,i5,3x,a2,i3,a2,'(N,',a3,')',a2,i3,a2,13x,
     1   '1.0000E+00*')
        write(60,2100)
        write(60,2200) (cs10(iflg10,k,j),j=1,no10(k,iflg10))
      else
        if (imt3(i).eq.4) write(60,2300) nucli,meta,imt3(i),k,
     1   no10(k,iflg10)+1,atom(natom),mass,metap(meta+1),
     2   react(imt3(i)),atom(iatom(i)),imass(i),metag(k+1)
        if (imt3(i).ne.4) write(60,2300) 
     1   nucli,meta,imt3(i),k-1,
     2   no10(k,iflg10)+1,atom(natom),mass,metap(meta+1),
     3   react(imt3(i)),atom(iatom(i)),imass(i),metag(k)
        write(60,2100)
        write(60,2200) (cs10(iflg10,k,j),j=1,no10(k,iflg10)),0.0
      endif
      enddo
  400 enddo
      stop
      end

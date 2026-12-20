\\ Verification independante des petits n : J_k comme quotient de polynomes en theta,
\\ derive directement de la definition de J_k (identite de cellule), sans la forme discrete.
\\ Num = sum_{l,m} C(k,l)C(k',m) l! m!/(l+m+1)! (k th)_{k-l} (k' th+1)_{k'-m} (th+1)_{l+m}
\\ Den = (k th + th + 1)_k (k' th + 1)_{k'}
poch(x,r)=my(p=1);for(i=0,r-1,p*=(x+i));p;
Ppoly(n,k)={my(kp=n-1-k,F,G,H,W,num,den,pa,pc);
  \\ F = sum_l k!/(k-l)! (k th)_{k-l} X^l
  pa=vector(k+1); pa[1]=1; for(j=1,k,pa[j+1]=pa[j]*(k*th+j-1));  \\ pa[j+1]=(k th)_j
  pc=vector(kp+1); pc[1]=1; for(j=1,kp,pc[j+1]=pc[j]*(kp*th+1+j-1));
  F=sum(l=0,k,k!/(k-l)!*pa[k-l+1]*X^l);
  G=sum(m=0,kp,kp!/(kp-m)!*pc[kp-m+1]*X^m);
  H=F*G;
  W=1; num=0;
  for(s=0,k+kp, num+=polcoef(H,s,X)*W/(s+1)!; W*=(th+1+s));
  den=poch(k*th+th+1,k)*pc[kp+1];
  num-den;}
e(n,c)=if(3*c<=n,10^9,(2*n-3*c)/(3*c-n));
\\ verifie qu'un polynome en y garde le signe sg (+1/-1) sur [lo,hi]
chk(P,lo,hi,sg)={my(nr);
  if(lo>hi,return(1));
  nr=polsturm(P,[lo,hi]);
  if(nr>0,return(0));
  sign(subst(P,y,(lo+hi)/2))==sg && sign(subst(P,y,lo))==sg && sign(subst(P,y,hi))==sg;}
run(n1,n2)={my(cnt=0,bad=List(),P,Pt,lo,hi,c0);
  for(n=n1,n2,
    for(k=0,n-1,
      my(dol=(k+1<=2*n/3 && k+2>=n/2), dor=(k>=n/2 && k-1<=2*n/3));
      if(!dol && !dor, next);
      P=Ppoly(n,k);
      Pt=numerator(subst(P,th,1/y)*y^(n-1));
      if(dol, lo=max(0,e(n,k+2)); hi=min(1,e(n,k+1)); cnt++;
              if(!chk(Pt,lo,hi,1), listput(bad,[n,k,"L"])));
      if(dor, lo=max(0,e(n,k)); hi=min(1,e(n,k-1)); cnt++;
              if(!chk(Pt,lo,hi,-1), listput(bad,[n,k,"R"])));
    ));
  [cnt,Vec(bad)];}

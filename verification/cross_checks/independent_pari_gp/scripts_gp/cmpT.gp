\r Tj_theirs.gp
x0=15605/100000; m0=15;
EbNB(i,m)=sum(l=0,min(i,m),binomial(i,l)*binomial(m,l)*l!*(i+m-l+1)!);
tailc(i)=(1+x0)^i*(i+1)!/(1-x0)^(i+2)-sum(m=0,m0,x0^m/m!*EbNB(i,m));
for(j=0,#Tth-1, my(mine=sum(i=0,j,stirling(j,i,2)*tailc(i))); print(j," theirs/mine = ",Tth[j+1]/mine*1.));

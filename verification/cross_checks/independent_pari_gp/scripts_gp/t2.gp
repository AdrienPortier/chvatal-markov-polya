\r cert.gp
print("c3(11/20)=",c3f(11/20)*1.," -> ",roundup3(c3f(11/20)),"  c4(1/2)=",c4f(1/2));
print("c3(31/50)=",c3f(31/50)*1.," -> ",roundup3(c3f(31/50)),"  c4(3/10)=",c4f(3/10)*1.," -> ",roundup3(c4f(3/10)));
t0=getabstime();
KL=Kpoly(lminus(11/20,roundup3(c3f(11/20))), mplus(1/2,c4f(1/2)));
print("KL built ms=",getabstime()-t0," deg s=",poldegree(KL,s));
KbL=subst(subst(subst(subst(absp(KL),aa,1/99),bb,1/67),PP,1),QQ,1/2);
print("deg Kbar=",poldegree(KbL,s), " min coeff>=0: ", vecmin(Vec(KbL))>=0);
TL=Ttail(KbL,33); tauL=404/100*TL*(204/201)^3; print("tauL = ",tauL*1.);
rat(ss,dg)=(ss+2)/(2*(ss+1))*((ss+1)/ss)^dg;
print("ratio s=34: ",rat(34,15)*1., " <=0.7944 ? ",rat(34,15)<=7944/10000, " ; s=31: ",rat(31,15)*1.," <=0.8302 ? ",rat(31,15)<=8302/10000);
KR=Kpoly(lplus(3/10,roundup3(c4f(3/10))), mminus(31/50,roundup3(c3f(31/50))));
KbR=subst(subst(subst(subst(absp(KR),aa,1/101),bb,1/66),PP,1),QQ,1/2);
TR=Ttail(KbR,30); tauR=404/100*TR*(31/(3015/100))^3; print("tauR = ",tauR*1., " deg ",poldegree(KbR,s));
system("rm -f K.gp"); write("K.gp","KL=",KL,";"); write("K.gp","KR=",KR,";"); write("K.gp","tauL=",tauL,";"); write("K.gp","tauR=",tauR,";");

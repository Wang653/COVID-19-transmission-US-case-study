function COV19_Hamilton()
day=30;
xdata=zeros(1,day);
for k=1:day
    xdata(k)=k;
end
%% period 1
Ydata=[51 63 68 71 79 85 94 97 98 101 102 105 107 109 110 112 115];
ydata=[Ydata 116 118 121 124 128 134 141 141 142 149 152 154 158];

N=367804;mu=0.01/365;Lambda=N*mu;alpha=1/7;w=0.01;sigma=1;gamma1=0.2;
gamma2=1/14;gamma3=1/7;xi1=2.3;xi2=1.15;xi3=0;p=0.1;q=0.01; am=alpha+mu;bh0=0; 

L=day; last=xdata(L);
Istart=1; Iend=last; step_siz=1;

x0(1)=6*10^(-7);  x0(2)=10^(-10); x0(3)=5*10^(-9); LB=[0 0 0]; 
E_0=50;V_0=100;H_0=30;R_0=0; D_0=7; I_0=ydata(1)-H_0-D_0-R_0; 
S_0=N-I_0-E_0-D_0-R_0-H_0; 
INITIAL=[S_0,E_0,I_0,H_0,R_0,V_0,D_0];
[x,~,residual,~,~,~,jacobian]=...
    lsqcurvefit(@Model_f, x0, xdata, ydata, LB);
ci=nlparci(x,residual,'jacobian',jacobian,'alpha',0.05);
fprintf('%.16f  %.16f\n',ci.');
be0=x(1);  bi0=x(2); bv0=x(3);
fprintf('be0=%f\tbi0=%f\tbv0=%f\n',be0*10^7,bi0*10^8,bv0*10^8);

u1=alpha+gamma1+mu;u2=q+gamma2+mu;u3=w+gamma3+mu;
RE=be0*Lambda/mu/u1;RI=alpha*(1-p)*bi0*Lambda/mu/u1/u2;
RH=alpha*bh0*(p+q*(1-p)/u2)*Lambda/mu/u1/u3;
RV=bv0*(xi1+xi2*alpha*(1-p)/u2+xi3*alpha*(p+q*(1-p)/u2)/u3)*Lambda/mu/sigma/u1;
R0=RE+RI+RH+RV;fprintf('RE=%.4f\tRI=%.4f\tRV=%.4f\tR0=%.4f\n',RE,RI,RV,R0);

[t0, Y0] = ode23(@Model_nCoV, (Istart:step_siz:Iend), INITIAL);

Curve0=Y0(:,3)+Y0(:,4)+Y0(:,5)+Y0(:,7);
I=Y0(:,3); H=Y0(:,4);E=Y0(:,2);V=Y0(:,6);

%% period 2 % gamma3=1/15; 
day=32; T=30; 
xdata1=zeros(1,day);
for k=1:day
    xdata1(k)=k+29;
end
ydata1=[158 163 175 180 182 192 213 234 240 241 255 256 269 310 326 342 354 368 ...
    376 404 447 487 531 566 640 694 717 772 843 939 999 1083]; 
L=day; last=xdata1(L);
Istart=30; Iend=last; step_siz=1;
x0=1;   LB=0;
E_0=100;V_0=100;H_0=H(30);R_0=100; D_0=13; I_0=I(30); 
S_0=N-I_0-E_0-D_0-R_0-H_0; 
INITIAL1=[S_0,E_0,I_0,H_0,R_0,V_0,D_0];
[x,~,residual,~,~,~,jacobian]=...
    lsqcurvefit(@Model_f1, x0, xdata1, ydata1, LB);
ci=nlparci(x,residual,'jacobian',jacobian,'alpha',0.05);
fprintf('%.16f  %.16f\n',ci.');
d1=x(1);
d2=0;d3=d1;
fprintf('d1=%f\td2=%f\td3=%f\n',d1,d2,d3);

[t10, Y1] = ode23(@Model_nCoV1, (Istart:step_siz:Iend), INITIAL1);

Curve1=Y1(:,3)+Y1(:,4)+Y1(:,5)+Y1(:,7);
I1=Y1(:,3); H1=Y1(:,4);E1=Y1(:,2);V1=Y1(:,6);
fprintf('E=%f\tV=%f\n',E1(32),V1(32));
%% period 3 %gamma3=1/15;%gamma1=0; p=0;
day=111;
xdata2=zeros(1,day);
for k=1:day
    xdata2(k)=k+60;
end
ydata2=[1083 1137 1178 1219 1275 1381 1423 1458 1486 1556 1645 1692 1751 1788 1842 1889 ...
       1941 1988 2065 2102 2121 2138 2174 2209 2277 2322 2356 2423 2445 2469 2525 2643 ...
       2704 2782 2818 2871 2909 2982 3076 3180 3255 3361 3457 3509 3684 3798 3939 4043 ...
       4160 4262 4360 4461 4539 4610 4721 4870 4985 5062 5203 5292 5360 5435 5511 5573 ...
       5617 5669 5749 5833 5927 6031 6109 6191 6278 6380 6501 6610 6694 6768 6813 6986 ...
       7085 7149 7232 7310 7360 7411 7513 7597 7683 7794 7853 7890 7947 8026 8113 8190 ...
       8271 8353 8394 8450 8479 8533 8625 8712 8769 8830 8901 8967 9007 9049 9119];
L=day; last=xdata2(L);add=74;
Istart=61; Iend=last+add; step_siz=1;
x0(1)=0.03;  LB=0;
E_0=500;V_0=2000;H_0=H1(32);R_0=450; D_0=30; I_0=I1(32);
S_0=N-I_0-E_0-D_0-R_0-H_0; 
INITIAL1=[S_0,E_0,I_0,H_0,R_0,V_0,D_0];
[x,~,residual,~,~,~,jacobian]=...
    lsqcurvefit(@Model_f2, x0, xdata2, ydata2, LB);
ci=nlparci(x,residual,'jacobian',jacobian,'alpha',0.05);
fprintf('%.16f  %.16f\n',ci.');
c=x;
fprintf('c=%f\tI_0=%f\n',c,I_0);

u1=alpha+gamma1+mu;u2=q+gamma2+mu;u3=w+gamma3+mu;
RE=be0*31*d1*(1-atan(-c*I_0)*2/pi)*Lambda/mu/u1;
RI=alpha*(1-p)*bi0*31*d1*(1-atan(-c*I_0)*2/pi)*Lambda/mu/u1/u2;
RH=alpha*bh0*(p+q*(1-p)/u2)*Lambda/mu/u1/u3;
RV=bv0*31*d1*(1-atan(-c*I_0)*2/pi)*(xi1+xi2*alpha*(1-p)/u2+xi3*alpha*(p+q*(1-p)/u2)/u3)*Lambda/mu/sigma/u1;
R0=RE+RI+RH+RV;fprintf('RE=%.4f\tRI=%.4f\tRV=%.4f\tR0=%.4f\n',RE,RI,RV,R0);
[t20, Y2] = ode23(@Model_nCoV2, (Istart:step_siz:Iend), INITIAL1);

Curve2=Y2(:,3)+Y2(:,4)+Y2(:,5)+Y2(:,7);
I2=Y2(:,3); H2=Y2(:,4);
fprintf('E=%.1f\tI=%.1f\tH=%.1f\nR=%.1f\tV=%.1f\n',Y2(123,2),Y2(123,3),Y2(123,4),Y2(123,5),Y2(123,6));

rt=[1 3 6 7 8 9 13 14 15 16 17 20 21 22 23 24 27 28 29 30 31 34 35 36 37 38 ...
    41 42 43 44 45 48 49 50 51 52 56 57 58 59 62 63 64 65 66 69 70 71 72 73 ...
    76 77 78 79 83 84 85 86 87 90 91 92 93 97 98 99 100 101 104 105 106 107 ...
    108 111 112 113 114 115 118 119 120 121 122 125 126 127 128 129 132 133 ...
    134 135 136 139 140 141 142 143 146 147 148 149 150 153 154 155 156 157 ...
    161 162 163 164 167 168 169 170 171];
AI=[19 24 38 36 37 28 32 25 26 24 26 19 14 16 19 24 21 20 20 21 24 31 36 55 ...
    61 63 66 74 114 118 114 119 127 159 181 206 328 338 401 478 611 637 659 ...
    692 793 889 929 1018 1058 864 955 983 1026 1101 1207 1210 1271 1289 1298 ...
    902 960 1078 1139 941 927 947 1048 1122 1309 1408 1360 1464 1481 1712 1588 ...
    1611 1515 1586 1838 1482 1537 1456 1411 1461 1466 1131 1192 1173 1398 1459 ...
    1311 1345 1330 1510 1585 1675 1519 1431 1367 1444 1519 1602 1644 1502 1573 ...
    1641 1701 901 983 1011 1069 1133 1283 1266 1276 1285 1285];
RH=[43 39 40 33 36 33 52 43 29 35 31 29 21 15 25 31 21 23 27 21 23 9 6 10 11 11 ...
    15 17 16 18 23 21 30 30 25 20 15 33 42 33 36 33 34 34 35 31 52 65 60 49 51 46 ...
    53 47 36 35 36 41 38 39 45 46 46 55 53 56 71 66 74 78 68 114 81 116 121 141 ...
    109 68 91 92 105 104 106 94 90 100 103 103 82 83 85 89 78 62 62 61 69 59 50 61 ...
    53 51 54 53 55 56 58 58 61 53 71 71 68 76 83 72 61];

t=1:30; t1=30:61; t2=61:171+add;

figure(1)
plot(t0, Curve0,'r',xdata,ydata,'bo','linewidth',1);
ylabel('Cumulative Confirmed Cases');
axis([1 30 50 inf])
ax=gca;ax.XTick=[1 5 10 15 20 25 30];
ax.XTickLabel={'4/1','4/5','4/10','4/15','4/20','4/25','4/30'};

figure(2)
plot(t10, Curve1,'r',xdata1,ydata1,'bo','linewidth',1);
ylabel('Cumulative Confirmed Cases');
axis([30 61 0 inf])
ax=gca;ax.XTick=[30 35 40 45 50 55 60];
ax.XTickLabel={'4/30','5/5','5/10','5/15','5/20','5/25','5/30'};

figure(3)
plot(t20,Curve2,'r',xdata2,ydata2,'bo','linewidth',1); 
ylabel('Cumulative Confirmed Cases');
axis([61 171 500 10000])
ax=gca;ax.XTick=[61 76 91 106 121 137 152 168];
ax.XTickLabel={'5/31','6/15','6/30','7/15','7/30','8/15','8/30','9/15'};

figure(4)

plot(t,H,'r',t1,H1,'r',t2,H2,'r',rt, RH,'ro','linewidth',1.5);
ylabel('Hospitalizations');
axis([1 180 0 400])
ax=gca;ax.XTick=[1 15 30 45 60 76 91 106 121 137 152 168];
ax.XTickLabel={'4/1','4/15','4/30','5/15','5/30','6/15','6/30','7/15' ...
    '7/30','8/15','8/30','9/15'};


Ys=zeros(1,171);Yd=zeros(1,171);
for j=1:30
    Ys(j)=Curve0(j);Yd(j)=ydata(j);
end
for j=31:61
    Ys(j)=Curve1(j-29);Yd(j)=ydata1(j-29);
end
for j=62:171
    Ys(j)=Curve2(j-60);Yd(j)=ydata2(j-60);
end
nmse=immse(Ys,Yd)/mean(Yd)/mean(Ys);
nrmse=sqrt(immse(Ys,Yd))/mean(Yd);
fprintf('NMSE=%.5f\tNRMSE=%.5f\n',nmse,nrmse);

    function dy=Model_nCoV(~,y)
        dy=zeros(7,1);
        dy(1) = Lambda-(be0*y(2)+bi0*y(3)+bv0*y(6))*y(1)-mu*y(1);
        dy(2) = (be0*y(2)+bi0*y(3)+bv0*y(6))*y(1)-(am+gamma1+mu)*y(2);
        dy(3) = alpha*(1-p)*y(2)-(q+gamma2+mu)*y(3);
        dy(4) = alpha*p*y(2)+q*y(3)-(w+gamma3+mu)*y(4);
        dy(5) = gamma2*y(3)+gamma3*y(4)-mu*y(5);
        dy(6) = xi1*y(2)+xi2*y(3)+xi3*y(4)-sigma*y(6);
        dy(7) = mu*y(3)+(mu+w)*y(4)+mu*y(5);
    end
    function f_curve=Model_f(x0,xdata)
        f_curve=zeros(1,L);   
        be0=x0(1); bi0=x0(2); bv0=x0(3);
        [t, y] = ode23(@Model_nCoV, (Istart:step_siz:Iend), INITIAL);
        
        for i=1:L
            ind=find(xdata(i)==t);
            f_curve(i)=y(ind,3)+y(ind,4)+y(ind,5)+y(ind,7);
        end
    end

    function dy=Model_nCoV1(t,y)
        dy=zeros(7,1);
        dy(1) = Lambda-(be0*y(2)+bi0*y(3)+bv0*y(6))*y(1)*(1+d1*(t-T))-mu*y(1);
        dy(2) = (be0*y(2)+bi0*y(3)+bv0*y(6))*y(1)*(1+d1*(t-T))-(am+gamma1+mu)*y(2);
        dy(3) = alpha*(1-p)*y(2)-(q+gamma2+mu)*y(3);
        dy(4) = alpha*p*y(2)+q*y(3)-(w+gamma3+mu)*y(4);
        dy(5) = gamma2*y(3)+gamma3*y(4)-mu*y(5);
        dy(6) = xi1*y(2)+xi2*y(3)+xi3*y(4)-sigma*y(6);
        dy(7) = mu*y(3)+(mu+w)*y(4)+mu*y(5);
    end
    function f_curve=Model_f1(x0,xdata)
        f_curve=zeros(1,L);   
        d1=x0;
        [t, y] = ode23(@Model_nCoV1, (Istart:step_siz:Iend), INITIAL1);
        
        for i=1:L
            ind=find(xdata(i)==t);
            f_curve(i)=y(ind,3)+y(ind,4)+y(ind,5)+y(ind,7);
        end
    end

    function dy=Model_nCoV2(~,y)
        dy=zeros(7,1);  %(1-atan(c*(y(3)-I_0))*2/pi) exp(-c*(y(3)-I_0))
        dy(1) = Lambda-(be0*y(2)+bi0*y(3)+bv0*y(6))*y(1)*(1+d1*31)* ...
            (1-atan(c*(y(3)-I_0))*2/pi)-mu*y(1);
        dy(2) = (be0*y(2)+bi0*y(3)+bv0*y(6))*y(1)*(1+d1*31)* ...
            (1-atan(c*(y(3)-I_0))*2/pi)-(am+gamma1+mu)*y(2);
        dy(3) = alpha*(1-p)*y(2)-(q+gamma2+mu)*y(3);
        dy(4) = alpha*p*y(2)+q*y(3)-(w+gamma3+mu)*y(4);
        dy(5) = gamma2*y(3)+gamma3*y(4)-mu*y(5);%+gamma1*y(2);
        dy(6) = xi1*y(2)+xi2*y(3)+xi3*y(4)-sigma*y(6);
        dy(7) = mu*y(3)+(mu+w)*y(4)+mu*y(5);
    end
    function f_curve=Model_f2(x0,xdata)
        f_curve=zeros(1,L);   
        c=x0(1);
        [t, y] = ode23(@Model_nCoV2, (Istart:step_siz:Iend), INITIAL1);
        
        for i=1:L
            ind=find(xdata(i)==t);
            f_curve(i)=y(ind,3)+y(ind,4)+y(ind,5)+y(ind,7);
        end
    end

end
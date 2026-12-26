%% Problem 12.2 | Continuous-discrete EKF
clear; clc
rng(100,'twister');
Ts=4; dt=.25; M=round(Ts/dt); N=300; t=(0:N)*Ts;
p.rho=1; p.area=380.1327; p.a=1.2272; p.g=981;
p.gamma=[.6;.7]; p.mu=[20;20]; p.rate=1/60;
G=[zeros(4,2);5*sqrt(2*p.rate)*eye(2)];
p.Q=G*G'; % continuous diffusion covariance, not Qd
C=[eye(2) zeros(2,4)]/(p.rho*p.area);
R=.1^2*eye(2); L=chol(R,'lower');
u0=[300;300]; b=p.gamma;
upper=flipud((1-b).*u0)+p.mu;
q0=[b.*u0+upper;upper];
xs=[p.rho*p.area*(q0/p.a).^2/(2*p.g);p.mu];
assert(norm(model(xs,u0,p),inf)<1e-9);
P0=diag([20^2*ones(1,4) 5^2 5^2]);
% Check the analytic Jacobian by central differences.
[~,A]=model(xs,u0,p); J=zeros(6);
for j=1:6
    v=zeros(6,1); v(j)=1e-5*xs(j);
    J(:,j)=(model(xs+v,u0,p)-model(xs-v,u0,p))/(2*v(j));
end
assert(norm(J-A,inf)<1e-7);
W=randn(2,M,N); V=L*randn(2,N+1);
results122=cell(1,2);
for test=1:2
    U=repmat(u0,1,N); time=t(1:N);
    if test==2
        U(1,time>=200 & time<600)=330;
        U(2,time>=600 & time<1000)=270;
    end
    X=zeros(6,N+1); X(:,1)=xs;
    % Nonlinear truth via Euler-Maruyama. Keep the same noise for both tests.
    for k=1:N
        x=X(:,k);
        for j=1:M
            x=x+dt*model(x,U(:,k),p)+sqrt(dt)*G*W(:,j,k);
        end
        X(:,k+1)=x;
    end
    Y=C*X+V;
    % The estimator receives Y, U and the initial prior only.
    [Xhat,innov,S]=filter122(Y,U,xs,P0,C,R,p,dt,M);
    H=X(1:4,:)/(p.rho*p.area); Hhat=Xhat(1:4,:)/(p.rho*p.area);
    rmse=@(e) sqrt(mean(e.^2,2));
    raw=rmse(Y-H(1:2,:)); filtered=rmse(Hhat-H);
    flowError=rmse(Xhat(5:6,:)-X(5:6,:));
    fprintf('\nTest %d | level RMSE [cm]\n',test);
    disp(table((1:4)',[raw;NaN;NaN],filtered,'VariableNames',{'Tank','Measured','EKF'}))
    fprintf('Flow RMSE [cm^3/s] F3 %.4f, F4 %.4f\n',flowError(1),flowError(2));
    results122{test}=struct('t',t,'U',U,'X',X,'Y',Y,'Xhat',Xhat,...
        'innovation',innov,'S',S,'levelRMSE',filtered,'flowRMSE',flowError);
    figure('Name',sprintf('12.2 | Test %d',test)); tiledlayout(3,2);
    truth=[H;X(5:6,:)]; est=[Hhat;Xhat(5:6,:)];
    for i=1:6
        nexttile; hold on; grid on
        if i<=2, plot(t,Y(i,:),'.','Color',[.7 .7 .7]); end
        plot(t,truth(i,:),'k','LineWidth',1.2);
        plot(t,est(i,:),'r--','LineWidth',1.2);
        if i<=4, ylabel(sprintf('h_%d [cm]',i));
        else, ylabel(sprintf('F_%d [cm^3/s]',i-2)); xlabel('Time [s]'); end
        if i==1, legend('Sensor','True','EKF','Location','best'); end
    end
    sgtitle(sprintf('Continuous-discrete EKF | Test %d',test));
end

function [Xhat,innov,S]=filter122(Y,U,x,P,C,R,p,dt,M)
n=size(Y,2); Xhat=zeros(6,n); innov=zeros(2,n); S=zeros(2,2,n);
for k=1:n
    % Discrete measurement update. Joseph covariance form.
    innov(:,k)=Y(:,k)-C*x;
    S(:,:,k)=C*P*C'+R;
    K=(P*C')/S(:,:,k);
    x=x+K*innov(:,k); T=eye(6)-K*C;
    P=T*P*T'+K*R*K'; Xhat(:,k)=x;
    if k==n, break; end
    % Continuous prediction. Integrate both ODEs together with RK4.
    u=U(:,k);
    for j=1:M
        [a,B]=rhs(x,P,u,p);
        [c,D]=rhs(x+dt*a/2,P+dt*B/2,u,p);
        [e,F]=rhs(x+dt*c/2,P+dt*D/2,u,p);
        [g,H]=rhs(x+dt*e,P+dt*F,u,p);
        x=x+dt*(a+2*c+2*e+g)/6;
        P=P+dt*(B+2*D+2*F+H)/6;
        P=(P+P')/2;
    end
    assert(all(isfinite(x)) && min(eig(P))>=-1e-8,'Invalid EKF prediction');
end
end

function [f,dP]=rhs(x,P,u,p)
[f,A]=model(x,u,p);
dP=A*P+P*A'+p.Q;
end

function [f,A]=model(x,u,p)
m=x(1:4); d=x(5:6); assert(all(m>0),'Tank mass must be positive');
q=p.a*sqrt(2*p.g*m/(p.rho*p.area));
in=[p.gamma.*u+q(3:4);flipud((1-p.gamma).*u)+d];
f=[p.rho*(in-q);p.rate*(p.mu-d)];
if nargout>1
    r=p.rho*q./(2*m);
    A=diag([-r;-p.rate;-p.rate]);
    A(1,3)=r(3); A(2,4)=r(4);
    A(3,5)=p.rho; A(4,6)=p.rho;
end
end

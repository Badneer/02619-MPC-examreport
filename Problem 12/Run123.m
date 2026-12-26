%% Problem 12.3 | EKF prediction-error identification (Parameter Estimation slide 14)
% Run standalone. Requires Optimization Toolbox. Physical states, known initial
% operating point shared by all candidates. Only the pump split fractions vary.
clear; clc
Ts=4; dt=.25; M=round(Ts/dt); N=300; t=(0:N)*Ts;
p.rho=1; p.area=380.1327; p.a=1.2272; p.g=981;
p.gamma=[.6;.7]; p.mu=[20;20]; p.rate=1/60;
G=[zeros(4,2);5*sqrt(2*p.rate)*eye(2)];
p.Q=G*G'; % continuous diffusion covariance, not Qd
C=[eye(2) zeros(2,4)]/(p.rho*p.area);
R=.1^2*eye(2);
u0=[300;300]; b=p.gamma;
upper=flipud((1-b).*u0)+p.mu;
q0=[b.*u0+upper;upper];
xs=[p.rho*p.area*(q0/p.a).^2/(2*p.g);p.mu];
assert(norm(model(xs,u0,p),inf)<1e-9);
P0=diag([20^2*ones(1,4) 5^2 5^2]);

% Truth uses Euler-Maruyama at 0.25 s. EKF uses coupled RK4 at 1 s.
cfg=struct('x',xs,'P',P0,'C',C,'R',R,'dt',1,'M',4);
assert(cfg.dt*cfg.M==Ts);
train=experiment(p,cfg,G,N,M,dt,123);
valid=experiment(p,cfg,G,N,M,dt,456);
thetaTrue=p.gamma; theta0=[.50;.60];
known=rmfield(p,'gamma');
% Keep simulation, initialization and final reporting strict.
J0=cost123(theta0,known,cfg,train);
objective=@(theta) trial123(theta,known,cfg,train,J0);
opts=optimoptions('fmincon','Algorithm','sqp','Display','iter',...
    'MaxIterations',50,'FiniteDifferenceStepSize',1e-5);
[thetaHat,~,exitflag,output]=fmincon(objective,theta0,[],[],[],[],...
    [.40;.50],[.80;.85],[],opts);
Jhat=cost123(thetaHat,known,cfg,train);
assert(isfinite(Jhat) && Jhat<=J0+1e-7,'No valid improvement. Check optimizer output.');
if exitflag<=0, warning('Optimizer did not confirm convergence. Inspect output.'); end
parameters=table(thetaTrue,theta0,thetaHat,100*abs(thetaHat-thetaTrue)./thetaTrue,...
    'VariableNames',{'True','Initial','Identified','AbsErrorPct'},...
    'RowNames',{'gamma1','gamma2'});
disp(parameters)
fprintf('Exit flag %d | training NLL per sample (constant omitted)\n',exitflag);
fprintf('Initial %.6f | identified %.6f | true %.6f\n',J0,Jhat,cost123(thetaTrue,known,cfg,train));
% Validation uses independent inputs and noise. No validation data in fmincon.
[~,Xt,et]=cost123(thetaTrue,known,cfg,valid);
[~,Xh,eh]=cost123(thetaHat,known,cfg,valid);
phat=p; phat.gamma=thetaHat;
figure('Name','12.3 | Independent validation'); tiledlayout(2,2);
scores=zeros(4,5); forecasts=cell(1,2);
for j=1:2
    horizons=[1 10]; h=horizons(j); idx=h+1:N+1;
    % Both forecasts start from their own posterior, with known planned U only.
    yt=forecast(Xt,valid.U,p,cfg,h);
    yh=forecast(Xh,valid.U,phat,cfg,h);
    if h==1
        assert(norm(yt-(valid.Y(:,idx)-et(:,idx)),inf)<1e-7);
        assert(norm(yh-(valid.Y(:,idx)-eh(:,idx)),inf)<1e-7);
    end
    actual=C*valid.X(:,idx); rmsrow=@(e) sqrt(mean(e.^2,2));
    scores(2*j-1:2*j,:)=[(1:2)' h*Ts*ones(2,1) rmsrow(yt-actual) ...
        rmsrow(yh-actual) rmsrow(yh-yt)];
    forecasts{j}=struct('time',t(idx),'trueModel',yt,'estimatedModel',yh,'actual',actual);
    for i=1:2
        nexttile
        plot(t(idx),actual(i,:),'k',t(idx),yt(i,:),'b--',t(idx),yh(i,:),'r:','LineWidth',1.2);
        title(sprintf('Tank %d | %d s ahead',i,h*Ts)); grid on
        xlabel('Target time [s]'); ylabel('Level [cm]');
        if i==1 && j==1, legend('Plant','True model','Identified model','Location','best'); end
    end
end
metrics=array2table(scores,'VariableNames',{'Tank','Ahead_s','TrueRMSE_cm',...
    'IdentifiedRMSE_cm','ForecastGapRMS_cm'});
disp(metrics)
figure('Name','12.3 | Training excitation');
stairs(t(1:N),train.U'); grid on; legend('F1','F2'); xlabel('Time [s]'); ylabel('Flow [cm^3/s]');
save(fullfile(fileparts(mfilename('fullpath')),'Results123.mat'),...
    'parameters','metrics','thetaHat','exitflag','output','train','valid','forecasts','cfg','p','t');

function data=experiment(p,c,G,N,M,dt,seed)
rng(seed,'twister');
% Independently selected pump levels held for 60 s.
U=300+60*repelem(randi(3,2,N/15)-2,1,15);
X=zeros(6,N+1); X(:,1)=c.x;
W=randn(2,M,N);
for k=1:N
    x=X(:,k);
    for j=1:M
        x=x+dt*model(x,U(:,k),p)+sqrt(dt)*G*W(:,j,k);
    end
    X(:,k+1)=x;
end
data=struct('U',U,'X',X,'Y',c.C*X+chol(c.R,'lower')*randn(2,N+1));
end

function J=trial123(theta,p,c,data,J0)
% Only rejected SQP trials get a penalty. Do not clip masses or hide code errors.
try
    J=cost123(theta,p,c,data);
catch err
    if ~strcmp(err.identifier,'PEM:InvalidTrial')
        rethrow(err);
    end
    J=J0+1e4;
end
end

function [J,Xhat,e]=cost123(theta,p,c,data)
p.gamma=theta(:);
[Xhat,e,S]=filter122(data.Y,data.U,c.x,c.P,c.C,c.R,p,c.dt,c.M);
J=0;
for k=1:size(e,2)
    [L,flag]=chol(S(:,:,k),'lower');
    assert(flag==0,'PEM:InvalidTrial','Invalid innovation covariance');
    z=L\e(:,k);
    J=J+sum(log(diag(L)))+.5*(z'*z);
end
J=J/size(e,2);
assert(isfinite(J),'PEM:InvalidTrial','Nonfinite cost');
end

function y=forecast(X,U,p,c,h)
y=zeros(2,size(X,2)-h); dt=c.dt;
for k=1:size(y,2)
    x=X(:,k);
    for l=k:k+h-1
        u=U(:,l);
        for j=1:c.M
            a=model(x,u,p); b=model(x+dt*a/2,u,p);
            d=model(x+dt*b/2,u,p); f=model(x+dt*d,u,p);
            x=x+dt*(a+2*b+2*d+f)/6;
        end
    end
    y(:,k)=c.C*x;
end
end

function [Xhat,innov,S]=filter122(Y,U,x,P,C,R,p,dt,M)
n=size(Y,2); Xhat=zeros(6,n); innov=zeros(2,n); S=zeros(2,2,n);
for k=1:n
    % Discrete measurement update. Joseph covariance form.
    innov(:,k)=Y(:,k)-C*x;
    S(:,:,k)=C*P*C'+R;
    K=(P*C')/S(:,:,k);
    x=x+K*innov(:,k); T=eye(6)-K*C;
    assert(all(isfinite(x)) && all(x(1:4)>0),'PEM:InvalidTrial','Invalid EKF update');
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
    assert(all(isfinite(x)) && all(isfinite(P(:))) && min(eig(P))>=-1e-8,'PEM:InvalidTrial','Invalid EKF prediction');
end
end

function [f,dP]=rhs(x,P,u,p)
[f,A]=model(x,u,p);
dP=A*P+P*A'+p.Q;
end

function [f,A]=model(x,u,p)
m=x(1:4); d=x(5:6); assert(all(isfinite(m) & m>0),'PEM:InvalidTrial','Tank mass must be finite and positive');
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

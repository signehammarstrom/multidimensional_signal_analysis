%% Preparatory

% 1: Y(w) = (1/8) sum( X(w-(2pi*t)/8 ) 

% 2: H = 8 when |w| < pi/8, H = 0 when pi/8 < |w| < pi
% H = 8*rect, |w| < pi/8

% 3: Nyqvist ws > 2B Yes we should get perfect reconstruction

% 4: Zero mean , independent noise

% 5: we should get mean = 0, std.dev = 0.1, because of perfect
% reconstruction

% 6: 4*Rect, where |w| < pi/4, Wider in the frequency spectrum and gain of
% 4 instead of 8

% 7: we should get mean = 0, std.dev = 0.1, because of perfect
% reconstruction

% 8: Subspace of signals in the frequency [-pi/4, pi/4]

% 9: If singular value matrix is diagonal it is a basis because of
% independent values. If values are zero we have redundancy and it is a
% frame.

% 10: Noise energy drop by 2 sigma^2/sqrt(2)

% 11: std.dev = sqrt(variance), 

% 12: frame subsapce frequency [-pi/8, pi/8]

% 13: No it could be anything if you choose the wrong samples

% 14: h0[k] = h1[−k],
%     g1[k] = (−1)^(1−k) * h1[1 − k]
%     g0[k] = (−1)^(k+1) * h1[k + 1] = g1[−k]

% 15: 

% 16: you will find the latest decomposed signal

% 17: We will get the reconstructed approximation, for every iteration of
% decomposing



%% Section 3.1

s=randn(1024,1);
S=fftshift(fft(s));
u=(-512:511)'*pi/512;
Rect8=(abs(u)<pi/8);
Sbl=S.*Rect8; %Create a pi/4-band-limited transform
sbl=ifft(ifftshift(Sbl));
figure(1);subplot(2,1,1);plot(0:1023,sbl);
title('band-limited signal');
subplot(2,1,2);plot(u,abs(Sbl));
title('Fourier transform of band-limited signal');

downsampl8=sbl(1:8:end);

upsampl8=zeros(1024,1);
upsampl8(1:8:end)=downsampl8;
figure(2);subplot(2,1,1);plot(0:1023,upsampl8);
title('The signal down-sampled with a factor 8');
subplot(2,1,2);plot(u,abs(fftshift(fft(upsampl8))));
title('Fourier transform of down-sampled signal');

rect8=ifft(fftshift(8*Rect8));
figure(3);
subplot(2,1,1);plot(-512:511,ifftshift(rect8));
title('Reconstructing filter rect8');
subplot(2,1,2);plot(u,abs(fftshift(fft(rect8))));

%Compute the reconstructing functions and plot a few of them:
for ix=0:127,
B8(:,ix+1)=circshift(rect8,8*ix);
end
figure(4);plot(0:1023,B8(:,[1 2 3]));

% QUESTION: What do the reconstructing functions look like? Are they in
% accordance with your expectations described in preparatory exercise 2?
% ANSWER: Yes they are a rect function

%Compute the reconstructed signal and compare it to the original signal:
sblrec8=B8*upsampl8(1:8:end);
figure(5);
subplot(2,1,1);plot(0:1023,sblrec8);
title('Reconstructed signal from factor 8 down-sampled signal');
subplot(2,1,2);plot(u,abs(fftshift(fft(sblrec8))));
title('Fourier transform of reconstructed signal');
fprintf('Reconstruction from factor 8 down-sampled signal (no noise)\n');

fprintf('Reconstruction error: %e\n',norm(sbl-sblrec8));
% QUESTION: What amount of noise do you get (mean and standard deviation)? 
% Is it consistent with your answer to preparatory exercise 3?
% Yes the error is very small

%% Section 3.2 Sampling noise

sigma=0.1;
downsampl8n=sbl(1:8:end)+sigma*randn(128,1);
upsampl8n=zeros(1,1024);
upsampl8n(1:8:end)=downsampl8n;

figure(6);
subplot(2,1,1);plot(0:1023,upsampl8n);
title('The signal down-sampled with a factor 8 with noise');
subplot(2,1,2);plot(u,abs(fftshift(fft(upsampl8n))));
title('Fourier transform of down-sampled signal with noise');

sblrec8n=B8*downsampl8n;
figure(7);subplot(2,1,1);plot(0:1023,sblrec8n);
title('Reconstructed signal from factor 8 down-sampled signal with noise');
subplot(2,1,2);plot(u,abs(fftshift(fft(sblrec8n))));
title('Fourier transform of reconstructed signal with noise');
err=sbl-sblrec8n;
fprintf('Reconstruction from factor 8 down-sampled signal with noise\n');
fprintf('Reconstruction error: mean %f std %f\n',mean(err),std(err));

% QUESTION: What amount of noise do you get (mean and standard deviation)? 
% Is it consistent with your answer to preparatory exercise 5?

% Yes pretty consistant, 0.001 and 0.105

downsampl4n=sbl(1:4:end)+sigma*randn(256,1);
upsampl4n=zeros(1,1024);
upsampl4n(1:4:end)=downsampl4n;

figure(8);
subplot(2,1,1);plot(0:1023,upsampl4n);
title('The signal down-sampled with a factor 4 with noise');
subplot(2,1,2);plot(u,abs(fftshift(fft(upsampl4n))));
title('Fourier transform of down-sampled signal with noise');

Rect4=(abs(u)<=pi/4);
rect4=ifft(fftshift(4*Rect4));
figure(9);
subplot(2,1,1);plot(-512:511,ifftshift(rect4));
title('Reconstructing filter rect4');
subplot(2,1,2);plot(u,abs(fftshift(fft(rect4))));
% Compute the reconstructing functions, they are multiples-of-4-shifts of  
% rect4, and plot a few of them:
for ix=0:255,
B4(:,ix+1)=circshift(rect4,4*ix);
end
figure(10);plot(0:1023,B4(:,[1 2 3])');

% QUESTION: What do the reconstructing functions look like in this case?
% Are they as you expected?
% ANSWER: Yes they look as expected

sblrec4b=B4*downsampl4n;
figure(11);subplot(2,1,1);plot(0:1023,sblrec4b);
title('Reconstructed signal from factor 4 down-sampled signal (basis)');
subplot(2,1,2);plot(u,abs(fftshift(fft(sblrec4b))));
title('Fourier transform of reconstructed signal (basis)');
err=sbl-sblrec4b;
fprintf('Reconstruction from factor 4 down-sampled signal (basis)\n');
fprintf('Reconstruction error: mean %f std %f\n',mean(err),std(err));

% QUESTION: What amount of noise do you get (mean and standard deviation)? 
% Is it consistent with your answer to preparatory exercise 7?
% ANSWER: Yes it is

[U, S, V] = svd(B4);
diagS  = diag(S);
zeros_S = find( diagS == 0); 

% Use the Matlab code that you wrote in preparatory exercise 9 to check that
% B4 is a basis.
% QUESTION: Does it give you the expected answer?
% ANSWER: It is a basis

%% Section 3.4

for ix=0:255,
F8(:,ix+1)=circshift(rect8,4*ix);
end

figure(13);plot(0:1023,F8(:,[1 2 3])');

% QUESTION: What do these functions look like? How do they differ from
% the reconstructing functions in the previous exercise? Compare!
% ANSWER: It is out of phase, the combination will not cancel each other.

% Reconstruct the signal:
sblrec4f=0.5*F8*downsampl4n;

figure(15);
subplot(2,1,1);plot(0:1023,sblrec4f);
title('Reconstructed signal from factor 4 down-sampled signal (frame)');
subplot(2,1,2);plot(u,abs(fftshift(fft(sblrec4f))));
title('Fourier transform of reconstructed signal (frame)');
err=sbl-sblrec4f;
fprintf('Reconstruction from factor 4 down-sampled signal (frame)\n');
fprintf('Reconstruction error: mean %f std %f\n',mean(err),std(err));

% QUESTION: Did you get a noise level in accordance with preparatory
% exercise 10?
% ANSWER: Yes it is a factor 1/sqrt(2)

[U, S, V] = svd(F8);
diagS  = diag(S);
zeros_S2 = find( diagS < 0.000001);
% QUESTION: Is it a proper frame?
% ANSWER: Yes 

%% Section 4.1

l=256;
u=((-l/2):(l/2-1))*2*pi/l;
s0=rand(1,l);
S0=fftshift(fft(ifftshift(s0)));
S=S0.*(abs(u)<pi/4);
s=real(ifftshift(ifft(fftshift(S))));
figure(1);plot(0:255,s);
title('Input signal');

[h0, g0, h1, g1]=wfilters('db3')

flength=length(h0);
u1=((-flength/2):(flength/2-1))*2*pi/flength;
figure(2);
subplot(4,1,1);plot(u1,abs(fftshift(fft(h0))));title('FT of h0');
subplot(4,1,2);plot(u1,abs(fftshift(fft(g0))));title('FT of g0');
subplot(4,1,3);plot(u1,abs(fftshift(fft(h1))));title('FT of h1');
subplot(4,1,4);plot(u1,abs(fftshift(fft(g1))));title('FT of g1');

% QUESTION: How would you characterise the filters in terms of their 
% frequency response functions?
% ANSWER:

% QUESTION: Are the filter coefficients related to each other in the way
% you expected?
% ANSWER:

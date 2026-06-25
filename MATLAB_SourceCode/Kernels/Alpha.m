function r = Alpha(spiketimes, deltat, slide)

alpha = 1/deltat; slides = 0:slide:32;
r = zeros(1, length(slides));
for t = 1:length(slides)
    result = 0;
    for i = 1:length(spiketimes)
        tau = slides(t) - spiketimes(i);
        result = result + Window(tau, alpha);
    end
    r(t) = result;
end
end

function result = Window(tau, alpha)

w = alpha^2 * tau * exp(-alpha*tau);

if (w >= 0)
    result = w;
else
    result = 0;
end
end
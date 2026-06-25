function r = Slidingwindow(spiketimes, deltat, slide)

slides = 0:slide:32;
r = zeros(1, length(slides));
for t = 1:length(r)
    result = 0;
    for i = 1:length(spiketimes)
        tau = slides(t) - spiketimes(i);
        result = result + Window(tau, deltat);
    end
    r(t) = result/deltat;
end
end

function result = Window(tau, deltat)

if (-deltat/2 <= tau) && (tau <= deltat/2)
    result = 1;
else
    result = 0;
end
end
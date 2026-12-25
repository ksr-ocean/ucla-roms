Water columns with k-epsilon vertical mixing (src/gls_mixing.F), 100 m deep,
horizontally uniform and doubly periodic, 10 hours. The title in the .in
file selects the case:

kato:      constant wind stress (u* = 0.01 m/s) on water at rest with
           N^2 = 1e-4 1/s^2, no rotation (Kato and Phillips, 1969)
rotating:  the same with f = 1e-4 1/s
cooling:   surface cooling of 5e-5 K m/s, no wind
bottom:    unstratified current of 0.2 m/s that decays by bed drag

The switches are in gls_mixing.opt. The history files also hold tke,
gls (= epsilon) and Lscale.

Depth where N^2 first exceeds 5e-5 1/s^2, after 10 hours:
kato 12.99 m, rotating 11.45 m, cooling 9.67 m.
In kato the turbulence (tke > 1e-5 m^2/s^2) then reaches 19.0 m. The growth
law 1.05 u* sqrt(t/N) gives 19.9 m.

replay/ tests the scheme alone against stored calls.

using Plots
using Base.Iterators
using StatsBase
using SparseArrays


function L2(n)
   L = spzeros(Int,n,n)
   for i in 1:n-1
   	L[i:i+1, i:i+1] += [0 1; 1 0]
   end
   dropzeros!(L)
   return L
end


function L22(m, n)
	Lm = L2(m)
	Ln = L2(n)
	Im = spdiagm(fill(1,m))
	In = spdiagm(fill(1,n))
	return kron(Lm, In) + kron(Im, Ln)
end


function totalEnergy(reservoirEnergies, spinAngles, connectivity)
	energy = sum(reservoirEnergies)
	for (spinAngle, neighbors) in zip(spinAngles, connectivity)
		for neighborSpinAngle in spinAngles[neighbors]
			energy += 1 - cos(spinAngle - neighborSpinAngle)/2
		end
	end
	return energy
end


function shellEnergy(reservoirEnergy, spinAngle, neighborSpinAngles)
	energy = reservoirEnergy
	for neighborSpinAngle in neighborSpinAngles
		energy += 1 - cos(spinAngle - neighborSpinAngle)
	end
	return energy
end


function shellVolume(shellEnergy, neighborSpinAngles)
	zc = cos.(neighborSpinAngles)
	zs = sin.(neighborSpinAngles)
	z = -(shellEnergy-length(neighborSpinAngles))/sqrt(sum(zc)^2+sum(zs)^2)
	if z <= -1
		volume = 2*pi
	elseif z >= 1
		volume = 0
	else 
		volume = 2*acos(z)
	end
	return volume
end


M = 100
N = 100


L = L22(N,M)
connectivity = [L[i,:].nzind for i in 1:M*N]
reservoirEnergies = zeros(M*N)
spinAngles = pi*rand(M*N) #reshape([rand(50,50)*2*pi pi*ones(50,50)], :)
shellEnergies = zeros(M*N)
shellVolumes = zeros(M*N)
for i in 1:M*N
	neighborSpinAngles = spinAngles[connectivity[i]]
	shellEnergies[i] = shellEnergy(reservoirEnergies[i], spinAngles[i], neighborSpinAngles)
	shellVolumes[i] = shellVolume(shellEnergies[i], neighborSpinAngles)
end


for t in cycle(1:5000)
	if t == 1
		heatmap(reshape(spinAngles,M,N), clims=(0,2*pi), cmap=:twilight)
		gui()
		println(totalEnergy(reservoirEnergies, spinAngles, connectivity))
	end

	k = sample(1:M*N, Weights(shellVolumes))
	neighborsk = connectivity[k]
	shellEnergyk = shellEnergies[k]

	reservoirEnergies[k] = -1
	spinAngles[k] = 0
	while reservoirEnergies[k] < 0
		reservoirEnergies[k] = shellEnergyk - length(neighborsk)
		spinAngles[k] = 2*pi*rand()
		for j in neighborsk
			reservoirEnergies[k] += cos(spinAngles[k] - spinAngles[j])
		end
	end

	for i in neighborsk
		neighborSpinAngles = spinAngles[connectivity[i]]
		shellEnergies[i] = shellEnergy(reservoirEnergies[i], spinAngles[i], neighborSpinAngles)
		shellVolumes[i] = shellVolume(shellEnergies[i], neighborSpinAngles)
	end
end
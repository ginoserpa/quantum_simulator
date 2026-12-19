
from dataclasses import dataclass, InitVar
from math import sqrt
import numpy as np

@dataclass
class Ket:
    amp: list[complex]
    make_normal: InitVar[bool] = False

    def __post_init__(self, make_normal: bool):
        
        # Check the length is 2^n
        amp_len=len(self.amp)
        if amp_len<2 or amp_len & (amp_len-1)!=0: # Basically the only way to modify the most significant bit by substracting 1 is for the number to be 10000 in binary
            raise TypeError ("ket number of amplitudes does ot correspond to an n_qubit")

        # Check all amplitudes are complex or float or int aand make them complex
        for a in self.amp:
            if not isinstance(a,(complex, int, float)):
                raise TypeError("Cannot make all amplitudes complex")
        self.amp = [complex(item) for item in self.amp]

        # Check for normalized if asked
        if make_normal:
            self = self.normalize()


    @classmethod
    def zero(cls):
        return cls([1,0])

    @classmethod
    def one(cls):
        return cls([0,1])


    def normalize(self):
        
        norm = 0
        for item in self.amp:
            norm += abs(item)**2
        sqrt_norm = sqrt(norm)

        self.amp = [item /sqrt_norm for item in self.amp]

        return self

    def __xor__(self, other):
        new_amp = []
        for i in self.amp:
            for j in other.amp:
                new_amp.append(i*j)
        return Ket(new_amp)
    
    def __str__(self) :
        num_qubits = len(self.amp).bit_length() - 1
        terms = []
        for i, a in enumerate(self.amp):
            if abs(a) > 1e-12:  # Skip zero-amplitude basis states
                ket_label = format(i, f"0{num_qubits}b")
                # Show real float if imaginary part is 0, otherwise complex
                coeff = f"{a.real:.4g}" if a.imag == 0 else f"({a.real:.4g}{a.imag:+.4g}j)"
                terms.append(f"{coeff}|{ket_label}>")
        return " + ".join(terms)

@dataclass
class Gate:
    values: list[list[complex]]

    def __post_init__(self):

        gate_dim = len(self.values)

        # Check the matrix is square
        for row in self.values:
            if len(row)!=gate_dim:
                raise TypeError("Gate must be a square matrix")

        # Check that dimension is 2^n x 2^n
        if gate_dim<2 or gate_dim&(gate_dim-1)!=0:
            raise TypeError("Matrix must have dimensions 2^n x 2^n")

        # Check and make all entries complex 
        # Could I have just make each row a ket and let the ket machinery take care of making it complex? 
        for i in range(gate_dim):
            for j in range(gate_dim):
                if not isinstance(self.values[i][j],(int, float, complex)):
                    raise TypeError("Gate entries must be convertible to complex")
                self.values[i][j]=complex(self.values[i][j])
    
    @classmethod    
    def I_gate(cls):
        return cls([ [1, 0] , [0 , 1]])

    @classmethod    
    def X_gate(cls):
        return cls([[0, 1], [1,0]])

    @classmethod    
    def Z_gate(cls):
        return cls([[1, 0], [0,-1]])

    def __matmul__(self, other):
        # First the self @ ket
        # Check that other is type ket
        if isinstance(other, Ket):
            if len(self.values)!=len(other.amp):
                raise TypeError("Dimension mismatch")
            np_mat = np.array(self.values)
            ket_amps =  np.array(other.amp)
            return Ket((np_mat @ ket_amps).tolist())

        # Check that other is another Gate
        if isinstance(other, Gate):
            if len(self.values)!=len(other.values):
                raise TypeError("Dimension mismatch")
            m_1 = np.array(self.values)
            m_2 = np.array(other.values)
            return Gate((m_1 @ m_2).tolist())
        
    def __xor__(self, other):
        if not isinstance(other, Gate):
            return NotImplemented
        res = np.kron(np.array(self.values), np.array(other.values))
        return Gate(res.tolist())


    @classmethod
    def CNOT_gate(cls) -> "Gate":
        return cls([[ 1, 0, 0, 0],
                    [ 0, 1, 0, 0],
                    [ 0, 0, 0, 1],
                    [ 0, 0, 1, 0] ])


    
    @classmethod    
    def H_gate(cls):
        return cls([[1/sqrt(2), 1/sqrt(2)], [1/sqrt(2), -1/sqrt(2)]])
    
#-----------------------------------------------------------------------

ket1 = Ket([1,2,3,4])
print(ket1)
print(ket1.normalize())

ket2 = Ket.zero()
ket3 = Ket.one()
print(ket2)
print(ket3)

print(ket1^ket3)

a = (Gate.H_gate() @ Gate.H_gate() ) @ Ket.zero()
print(a)

# two single qubits in the 0 state forming a 2 qubit state
two_0_0 = (Ket.zero() ^ Ket.zero())

# Now a gate that applies H to the first qubit and I to the second. So just H to the first qubit
H_cross_I = (Gate.H_gate() ^ Gate.I_gate())


bell = Gate.CNOT_gate() @ H_cross_I @ two_0_0
print(bell)
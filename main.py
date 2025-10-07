from sympy import *
import numpy as np

DIFF = 0.00001

class Func():
    def __init__(self, expr, symbol):
        self.expr = expr
        self.symbol = symbols(symbol)
    
    def setup(self):
        self.expr = sympify(self.expr)
        self.poly = Poly(self.expr, self.symbol)
    
    def deritive(self, x):
        res = 0
        k = self.poly.all_coeffs()
        for i, coef in enumerate(k):
            if i == len(k) - 1:
                continue
            res += coef * (len(k) - i - 1) * x**(len(k) - i - 2)
        return res
    
    def f(self, x):
        res = 0
        k = self.poly.all_coeffs()
        for i, coef in enumerate(k):
            if coef == 0:
                continue
            res += coef * x**(len(k) - i - 1)
        return res
    
    def U(self, a, b):
        s = 0
        x = a
        while x < b:
            s += max(self.f(x), self.f(x+DIFF)) * DIFF
            x += DIFF
        return s
    
    def L(self, a, b):
        s = 0
        x = a
        while x < b:
            s += min(self.f(x), self.f(x+DIFF)) * DIFF
            x += DIFF
        return s
    
    def riemann_sum(self, a, b):
        x = np.arange(a, b, DIFF)
        y = self.f(x)
        return np.sum(y*DIFF)
    
    def get_definite_integral(self, a, b):
        return self.riemann_sum(a, b)
    
    def get_indefinite_integral(self):
        res = ""
        k = self.poly.all_coeffs()
        for i, coef in enumerate(k):
            if coef == 0: 
                continue
            power = len(k) - i - 1
            new_coef = coef / (power + 1)
            new_power = power + 1
            
            if res and new_coef > 0:
                res += " + "
            elif new_coef < 0:
                res += " - " if res else "-"
                new_coef = abs(new_coef)
            
            if new_power == 0:
                res += f"{new_coef}"
            elif new_power == 1:
                res += f"{new_coef}*{self.symbol}"
            else:
                res += f"{new_coef}*{self.symbol}^{new_power}"
        
        res += " + C"
        return res

def main():
    wh = input("What will be used as main symbol: ")
    expr = input(f"Input a function of {wh} (like 2*{wh}**2 + 3*{wh} + 1): ")

    fun = Func(expr, wh)
    fun.setup()
    
    n = input("Input function (diff, inter, sint, exit): ")
    while n != "exit":
        if n == "diff":
            try:
                x = float(input(f"Input {wh}: "))
                print(f"Derivative at {wh}={x}: {fun.deritive(x)}")
            except ValueError:
                print("Invalid input. Please enter a number.")
        elif n == "inter":
            try:
                left = float(input("Input left: "))
                right = float(input("Input right: "))
                if left <= right:
                    print(f"Approximate Integral: {fun.get_definite_integral(left, right)}")
                else:
                    print(f"Approximate Integral: {-fun.get_definite_integral(right, left)}")
            except ValueError:
                print("Invalid input. Please enter numbers.")
        elif n == "sint":
            print(f"Indefinite Integral: {fun.get_indefinite_integral()}")
        else:
            print("Invalid command. Please use: diff, inter, sint, or exit")
        
        n = input("\nInput function (diff, inter, sint, exit): ")
    
    print("---FINISHED---")


if __name__ == "__main__":
    main()
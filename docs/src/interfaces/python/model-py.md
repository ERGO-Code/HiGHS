# [Modelling](@id model-py)

HiGHS has a rudimentary modelling language that allows models to be built and run using `highspy`.

Below is an example of building a mathematical LP. The functions used are documented in detail below
```
# model and solve the LP
#
# maximize 10 x1 + 25x2
# s. t.       x1 +  2x2 <=  80
#             x1 +  4x2 <= 120
#             x1 >= 0; x2 >= 0
import highspy

h = highspy.Highs()

x1 = h.addVariable()
x2 = h.addVariable()

h.addConstr(x1 + 2*x2 <=  80)
h.addConstr(x1 + 4*x2 <= 120)

h.maximize(10*x1 + 25*x2)

print("x1 = ", h.val(x1))
print("x2 = ", h.val(x2))
```

## addVariable

Adds a variable to the model. By default it is continuous,
non-negative, with zero objective coefficient, and has no name
associated with it.

```
addVariable(lb = 0, ub = kHighsInf, obj = 0, type=HighsVarType.kContinuous, name = None)
```

## addConstr

Adds a constraint to the model. Use `<=`, `==` or `>=` to set the bounds
on a linear expression, as in `h.addConstr(x1 + 2*x2 <= 80)`. Passing
an expression without bounds raises `HighsError`.

```
addConstr(expr, name = None)
```

## maximize

Calls HiGHS to maximize the objective. By default it uses the
objective coefficients defined when the variables were added to the
model. However, a linear function can be passed as an argument.

```
maximize(obj=None)
```

## minimize

Calls HiGHS to minimize the objective. By default it uses the
objective coefficients defined when the variables were added to the
model. However, a linear function can be passed as an argument.

```
minimize(obj=None)
```

## val

Extracts the current value of a particular variable

```
val(var)
```

## vals

Extracts the current values of a particular set of variables

```
vals(idxs)
```

## MIP Example

Use `addIntegral()` for an integer variable and `addVariable()` for a
continuous variable. Both are non-negative by default.

```python
import highspy

h = highspy.Highs()
x = h.addIntegral()
y = h.addVariable()
h.addConstr(2*x + 3*y <= 10.6)
h.maximize(x + y)

if h.getModelStatus() == highspy.HighsModelStatus.kOptimal:
    print(h.vals([x, y]))
```

The optimal solution is `x = 5`, `y = 0.2`. If both variables were
continuous, the optimum would be `x = 5.3`, `y = 0`.

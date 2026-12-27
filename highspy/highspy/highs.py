from __future__ import annotations

import re
import sys
from collections.abc import Iterable, Iterator, Mapping, Sequence
from itertools import product
from numbers import Integral
from threading import Lock, RLock, Thread, local
from typing import TYPE_CHECKING, Any, Callable, Literal, SupportsIndex, Union, cast, overload
from weakref import proxy

import numpy as np

if sys.version_info >= (3, 10):
    from typing import TypeAlias
else:
    from typing_extensions import TypeAlias

if sys.version_info >= (3, 11):
    from typing import Self
else:
    from typing_extensions import Self

from ._core import (
    HighsStatus,
    HighsVarType,
    ObjSense,
    _Highs,  # type: ignore
    cb,  # type: ignore
    kHighsInf,
)

# TYPE_CHECKING: provide precise generic types for static analysis
# Runtime: use plain types compatible with Python 3.8 and older numpy
if TYPE_CHECKING:
    ndarray_object_type = np.ndarray[Any, np.dtype[np.object_]]

    # Leaf types that resolve to a single scalar
    HighspyLeafTypes: TypeAlias = Union[int, Integral, "highs_var", "highs_cons", "highs_linear_expression"]

    # Recursive index type: nested Mappings with leaf values
    HighspyNestedIndex: TypeAlias = Union[
        HighspyLeafTypes,
        Mapping[Any, "HighspyNestedIndex"],
        Sequence[HighspyLeafTypes],
        np.ndarray[Any, np.dtype[Any]],
    ]

    # Recursive result type mirroring the nesting structure
    HighspyNestedResult: TypeAlias = Union[
        float,
        bool,
        Mapping[Any, "HighspyNestedResult"],
        np.ndarray[Any, np.dtype[np.float64]],
    ]

    HighspyIndexCollectionTypes: TypeAlias = Union[
        int,
        Integral,
        "highs_var",
        "highs_cons",
        "highs_linear_expression",
        Mapping[Any, HighspyNestedIndex],
        Sequence[Union[int, Integral, "highs_var", "highs_cons", "highs_linear_expression"]],
        np.ndarray[Any, np.dtype[Any]],
    ]
else:
    # backwards typing support information for HighspyArray
    # Use re.match to strip non-numeric suffixes (e.g. "0rc1") before converting
    # to int, so that pre-release numpy versions don't raise a ValueError here.
    np_version = tuple(int(re.match(r"\d+", part).group()) for part in np.__version__.split("."))
    if sys.version_info >= (3, 9) and np_version >= (1, 22, 0):
        ndarray_object_type = np.ndarray[Any, np.dtype[np.object_]]
    else:
        ndarray_object_type = np.ndarray

    HighspyIndexCollectionTypes: TypeAlias = Union[
        int,
        Integral,
        "highs_var",
        "highs_cons",
        "highs_linear_expression",
        Mapping[Any, Any],
        Sequence[Any],
        np.ndarray,
    ]

# Shared aliases keep the typing readable
HighspyScalarTypes: TypeAlias = Union[float, int]
HighspyExpressionTypes: TypeAlias = "highs_linear_expression"
HighspyLinearExpressionInputTypes: TypeAlias = Union[HighspyScalarTypes, "highs_var", "highs_linear_expression"]
HighspyExpressionInputTypes: TypeAlias = Union["highs_var", "highs_linear_expression", HighspyScalarTypes]
HighspyConstraintTypes: TypeAlias = "highs_linear_expression"
HighspyArrayItemTypes: TypeAlias = Union["highs_var", "highs_linear_expression"]


class HighsError(Exception):
    """Base exception for highspy errors."""


class HighsStatusError(HighsError):
    """Raised when a HiGHS operation returns an unsuccessful status."""

    def __init__(self, operation: str, status: HighsStatus):
        self.operation = operation
        self.status = status
        super().__init__(f"{operation} failed with HiGHS status {status.name}")


class Highs(_Highs):
    """
    HiGHS solver interface
    """

    __handle_keyboard_interrupt: bool = False
    __handle_user_interrupt: bool = False
    __solver_should_stop: bool = False
    __solver_stopped: RLock = RLock()
    __solver_started: Lock = Lock()
    __solver_status: HighsStatus | None = None

    def __init__(self):
        super().__init__()
        self.callbacks = [HighsCallback(cb.HighsCallbackType(_), self) for _ in range(int(cb.HighsCallbackType.kCallbackMax) + 1)]
        self.enableCallbacks()

    # support 'with' syntax (context manager)
    def __enter__(self):
        return self

    # support 'with' syntax (context manager)
    def __exit__(self, exc_type, exc_value, traceback):
        if self.is_solver_running():
            self.cancelSolve()
            self.wait()

        self.clear()

    # Silence logging
    def silent(self, turn_off_output: bool = True):
        """
        Disables solver output to the console.
        """
        super().setOptionValue("output_flag", not turn_off_output)

    # solve
    def solve(self) -> HighsStatus | None:
        """Runs the solver on the current problem.

        Returns:
            A HighsStatus object containing the solve status.
        """
        if not self.HandleKeyboardInterrupt:
            return super().run()
        else:
            return self.joinSolve(self.startSolve())

    def startSolve(self) -> Thread:
        """
        Starts the solver in a separate thread.  Useful for handling KeyboardInterrupts.
        Do not attempt to modify the model while the solver is running.

        Returns:
            A Thread object representing the solver thread.
        """
        if not self.is_solver_running():
            self.__solver_started.acquire()
            self.__solver_should_stop = False
            self.__solver_status = None

            t = Thread(target=Highs.__solve, args=(self,), daemon=True)
            t.start()

            # wait for solver thread to start to avoid synchronization issues
            try:
                self.__solver_started.acquire(True)
            finally:
                self.__solver_started.release()
            return t
        else:
            raise HighsError("Solver is already running.")

    def is_solver_running(self) -> bool:
        is_running = True
        try:
            # try to acquire lock, if we can't, solver is already running
            is_running = not self.__solver_stopped.acquire(False)
            return is_running
        finally:
            if not is_running:
                self.__solver_stopped.release()

    # internal solve method for use with threads
    # will set the status of the solver when finished and release the shared lock
    def __solve(self) -> None:
        try:
            self.__solver_stopped.acquire(True)
            self.__solver_started.release()  # allow main thread to continue
            self.__solver_status = super().run()

            # avoid potential deadlock in Windows
            # can remove once HiGHS is updated to handle this internally
            _Highs.resetThreadScheduler(False)
        finally:
            self.__solver_stopped.release()

    def joinSolve(self, solver_thread: Thread | None = None, interrupt_limit: int = 5) -> HighsStatus | None:
        """
        Waits for the solver to finish. If solver_thread is provided, it will handle KeyboardInterrupts.

        Args:
            solver_thread: A Thread object representing the solver thread (optional).
            interrupt_limit: The number of times to allow KeyboardInterrupt before forcing termination (optional).

        Returns:
            A HighsStatus object containing the solve status.
        """
        result: tuple[bool, HighsStatus | None] = (False, None)

        if solver_thread is not None and interrupt_limit <= 0:
            try:
                while not result[0]:
                    result = self.wait(0.1)
                return result[1]

            except KeyboardInterrupt:
                print("KeyboardInterrupt: Waiting for HiGHS to finish...")
                self.cancelSolve()

        elif interrupt_limit > 0:
            for count in range(interrupt_limit):
                try:
                    while not result[0]:
                        result = self.wait(0.1)
                    return result[1]

                except KeyboardInterrupt:
                    print(f"Ctrl-C pressed {count + 1} times: Waiting for HiGHS to finish. ({interrupt_limit} times to force termination)")
                    self.cancelSolve()

            # if we reach this point, we should force termination
            print("Forcing termination...")
            sys.exit(1)

        try:
            # wait for shared lock, i.e., solver to finish
            self.__solver_stopped.acquire(True)
        except KeyboardInterrupt:
            pass  # ignore additional KeyboardInterrupt here
        finally:
            self.__solver_stopped.release()

        return self.__solver_status

    def wait(self, timeout: float = -1.0) -> tuple[bool, HighsStatus | None]:
        result: tuple[bool, HighsStatus | None] = (False, None)

        try:
            result = (
                self.__solver_stopped.acquire(True, timeout=timeout),
                self.__solver_status,
            )
            return result
        finally:
            if result[0]:
                self.__solver_status = None  # reset status
                self.__solver_stopped.release()

    def optimize(self) -> HighsStatus | None:
        """
        Alias for the solve method.
        """
        return self.solve()

    def getObjective(self) -> tuple[HighspyExpressionTypes, ObjSense]:
        """
        Retrieves the current objective function (as a linear expression) and sense.
        """
        lp = super().getLp()
        assert isinstance(lp.col_cost_, np.ndarray)
        nonzero_idxs = np.nonzero(lp.col_cost_)

        objective = highs_linear_expression()
        objective.idxs = nonzero_idxs[0].tolist()
        objective.vals = lp.col_cost_[nonzero_idxs].tolist()
        objective.constant = lp.offset_

        return objective, super().getObjectiveSense()[1]

    # reset the objective
    def setObjective(self, obj: HighspyExpressionInputTypes | None = None, sense: ObjSense | None = None):
        """
        Updates the costs.

        Args:
            obj: An optional highs_linear_expression representing the new objective function.
            sense: An optional ObjSense value representing the new objective sense.

        Raises:
            Exception: If obj is an inequality or not a highs_linear_expression.
        """
        if obj is not None:
            # if we have a single variable, wrap it in a linear expression
            expr = obj if isinstance(obj, highs_linear_expression) else highs_linear_expression(obj)

            if expr.bounds is not None:
                raise HighsError("Objective cannot be an inequality")

            # reset objective
            super().changeColsCost(
                self.numVariables,
                np.arange(self.numVariables, dtype=np.int32),
                np.full(self.numVariables, 0, dtype=np.float64),
            )

            # if we have duplicate variables, add the vals
            idxs, vals = expr.unique_elements()
            super().changeColsCost(len(idxs), idxs, vals)
            super().changeObjectiveOffset(expr.constant or 0.0)

        if sense is not None:
            super().changeObjectiveSense(sense)

    # reset the objective and sense, then solve
    def minimize(self, obj: HighspyExpressionInputTypes | None = None) -> HighsStatus | None:
        """
        Solves a minimization of the objective and optionally updates the costs.

        Args:
            obj: An optional highs_linear_expression representing the new objective function.

        Raises:
            Exception: If obj is an inequality or not a highs_linear_expression.

        Returns:
            A HighsStatus object containing the solve status after minimization.
        """
        self.setObjective(obj, ObjSense.kMinimize)
        return self.solve()

    # reset the objective and sense, then solve
    def maximize(self, obj: HighspyExpressionInputTypes | None = None) -> HighsStatus | None:
        """
        Solves a maximization of the objective and optionally updates the costs.

        Args:
            obj: An optional highs_linear_expression representing the new objective function.

        Raises:
            Exception: If obj is an inequality or not a highs_linear_expression.

        Returns:
            A HighsStatus object containing the solve status after maximization.
        """
        self.setObjective(obj, ObjSense.kMaximize)
        return self.solve()

    @staticmethod
    @overload
    def internal_get_value(
        array_values: Sequence[float] | np.ndarray[Any, np.dtype[np.float64]],
        index_collection: int | Integral | highs_var | highs_cons,
    ) -> float: ...

    @staticmethod
    @overload
    def internal_get_value(
        array_values: Sequence[float] | np.ndarray[Any, np.dtype[np.float64]],
        index_collection: highs_linear_expression,
    ) -> float | bool: ...

    @staticmethod
    @overload
    def internal_get_value(
        array_values: Sequence[float] | np.ndarray[Any, np.dtype[np.float64]],
        index_collection: Mapping[Any, Mapping[Any, int | Integral | highs_var | highs_cons]],
    ) -> Mapping[Any, Mapping[Any, float]]: ...

    @staticmethod
    @overload
    def internal_get_value(
        array_values: Sequence[float] | np.ndarray[Any, np.dtype[np.float64]],
        index_collection: Mapping[Any, int | Integral | highs_var | highs_cons],
    ) -> Mapping[Any, float]: ...

    @staticmethod
    @overload
    def internal_get_value(
        array_values: Sequence[float] | np.ndarray[Any, np.dtype[np.float64]],
        index_collection: Mapping[Any, Any],
    ) -> Mapping[Any, Any]: ...

    @staticmethod
    @overload
    def internal_get_value(
        array_values: Sequence[float] | np.ndarray[Any, np.dtype[np.float64]],
        index_collection: Sequence[Any] | np.ndarray[Any, np.dtype[Any]],
    ) -> np.ndarray[Any, np.dtype[np.float64]]: ...

    @staticmethod
    def internal_get_value(
        array_values: Sequence[float] | np.ndarray[Any, np.dtype[np.float64]],
        index_collection: HighspyIndexCollectionTypes,
    ) -> float | bool | Mapping[Any, Any] | np.ndarray[Any, np.dtype[np.float64]]:
        """
        Internal method to get the value of an index from an array of values. Could be value or dual, variable or constraint.
        """
        if isinstance(index_collection, (int, Integral, highs_var, highs_cons)):
            return array_values[int(index_collection)]

        elif isinstance(index_collection, highs_linear_expression):
            return index_collection.evaluate(array_values)

        elif isinstance(index_collection, Mapping):
            return {k: Highs.internal_get_value(array_values, v) for k, v in index_collection.items()}

        else:
            return np.asarray([Highs.internal_get_value(array_values, v) for v in index_collection])

    @overload
    def val(self, var: int | Integral | highs_var | highs_cons) -> float: ...

    @overload
    def val(self, var: highs_linear_expression) -> float | bool: ...

    @overload
    def val(self, var: Mapping[Any, int | Integral | highs_var | highs_cons]) -> Mapping[Any, float]: ...

    @overload
    def val(self, var: Mapping[Any, Any]) -> Mapping[Any, Any]: ...

    @overload
    def val(self, var: Sequence[Any] | np.ndarray[Any, np.dtype[Any]]) -> np.ndarray[Any, np.dtype[np.float64]]: ...

    def val(
        self,
        var: HighspyIndexCollectionTypes,
    ):
        """
        Gets the value of a variable/index or expression in the solution.

        Args:
            var: A highs_var/index or highs_linear_expression object representing the variable.

        Returns:
            The value of the variable in the solution.
        """
        return Highs.internal_get_value(super().getSolution().col_value, var)

    @overload
    def vals(self, idxs: int | Integral | highs_var | highs_cons) -> float: ...

    @overload
    def vals(self, idxs: highs_linear_expression) -> float | bool: ...

    @overload
    def vals(self, idxs: Mapping[Any, int | Integral | highs_var | highs_cons]) -> Mapping[Any, float]: ...

    @overload
    def vals(self, idxs: Mapping[Any, Any]) -> Mapping[Any, Any]: ...

    @overload
    def vals(self, idxs: Sequence[Any] | np.ndarray[Any, np.dtype[Any]]) -> np.ndarray[Any, np.dtype[np.float64]]: ...

    def vals(
        self,
        idxs: HighspyIndexCollectionTypes,
    ):
        """
        Gets the values of multiple variables in the solution.

        Args:
            idxs: A collection of highs_var objects representing the variables. Can be a Mapping (e.g., dict) where keys are variable names and values are highs_var objects, or an iterable of highs_var objects.

        Returns:
            If idxs is a Mapping, returns a dict where keys are the same keys from the input idxs and values are the solution values of the corresponding variables. If idxs is an iterable, returns a list of solution values for the variables.
        """
        return Highs.internal_get_value(super().getSolution().col_value, idxs)

    def variableName(self, var: int | Integral | highs_var):
        """
        Retrieves the name of a specific variable.

        Args:
            var: A highs_var object representing the variable.

        Raises:
            Exception: If the variable name cannot be found.

        Returns:
            The name of the specified variable.
        """
        [status, name] = super().getColName(int(var))

        if status != HighsStatus.kOk:
            raise HighsStatusError("Variable name not found", status)
        return name

    @overload
    def variableNames(self, idxs: Mapping[Any, highs_var | int | Integral]) -> dict[Any, str]: ...

    @overload
    def variableNames(self, idxs: Iterable[highs_var | int | Integral]) -> list[str]: ...

    def variableNames(self, idxs: Iterable[highs_var | int | Integral]):
        """
        Retrieves the names of multiple variables.

        Args:
            idxs: An iterable of highs_var objects or a mapping where keys are identifiers and values are highs_var objects.

        Raises:
            Exception: If any variable name cannot be found.

        Returns:
            If idxs is a mapping, returns a dict where keys are the same keys from the input idxs and values are the names of the corresponding variables.
            If idxs is an iterable, returns a list of names for the specified variables.
        """
        if isinstance(idxs, Mapping):
            convert: Mapping[Any, highs_var | int | Integral] = idxs
            return {key: self.variableName(v) for key, v in convert.items()}
        else:
            return [self.variableName(v) for v in idxs]

    def allVariableNames(self) -> list[str]:
        """
        Retrieves the names of all variables in the model.

        Returns:
            A list of strings representing the names of all variables.
        """
        return super().getLp().col_names_

    @overload
    def variableValue(self, var: int | Integral | highs_var) -> float: ...

    @overload
    def variableValue(self, var: highs_linear_expression) -> float | bool: ...

    @overload
    def variableValue(self, var: Mapping[Any, int | Integral | highs_var | highs_cons]) -> Mapping[Any, float]: ...

    @overload
    def variableValue(self, var: Mapping[Any, Any]) -> Mapping[Any, Any]: ...

    @overload
    def variableValue(self, var: Sequence[Any] | np.ndarray[Any, np.dtype[Any]]) -> np.ndarray[Any, np.dtype[np.float64]]: ...

    def variableValue(
        self,
        var: HighspyIndexCollectionTypes,
    ):
        """
        Retrieves the value of a specific variable in the solution.

        Args:
            var: A highs_var object representing the variable.

        Returns:
            The value of the specified variable in the solution.
        """
        return self.val(var)

    @overload
    def variableValues(self, idxs: int | Integral | highs_var) -> float: ...

    @overload
    def variableValues(self, idxs: highs_linear_expression) -> float | bool: ...

    @overload
    def variableValues(self, idxs: Mapping[Any, int | Integral | highs_var | highs_cons]) -> Mapping[Any, float]: ...

    @overload
    def variableValues(self, idxs: Mapping[Any, Any]) -> Mapping[Any, Any]: ...

    @overload
    def variableValues(self, idxs: Sequence[Any] | np.ndarray[Any, np.dtype[Any]]) -> np.ndarray[Any, np.dtype[np.float64]]: ...

    def variableValues(
        self,
        idxs: HighspyIndexCollectionTypes,
    ):
        """
        Retrieves the values of multiple variables in the solution.

        Args:
            idxs: A collection of highs_var objects representing the variables. Can be a Mapping (e.g., dict) where keys are variable names and values are highs_var objects, or an iterable of highs_var objects.

        Returns:
            If idxs is a Mapping, returns a dict where keys are the same keys from the input idxs and values are the solution values of the corresponding variables. If idxs is an iterable, returns a list of solution values for the variables.
        """
        return self.vals(idxs)

    def allVariableValues(self):
        """
        Retrieves the values of all variables in the solution.

        Returns:
            A list of values for all variables in the solution.
        """
        return super().getSolution().col_value

    @overload
    def variableDual(self, var: int | Integral | highs_var) -> float: ...

    @overload
    def variableDual(self, var: highs_linear_expression) -> float | bool: ...

    @overload
    def variableDual(self, var: Mapping[Any, int | Integral | highs_var | highs_cons]) -> Mapping[Any, float]: ...

    @overload
    def variableDual(self, var: Mapping[Any, Any]) -> Mapping[Any, Any]: ...

    @overload
    def variableDual(self, var: Sequence[Any] | np.ndarray[Any, np.dtype[Any]]) -> np.ndarray[Any, np.dtype[np.float64]]: ...

    def variableDual(
        self,
        var: HighspyIndexCollectionTypes,
    ):
        """
        Retrieves the dual value of a specific variable/index or expression in the solution.

        Args:
            var: A highs_var object representing the variable.

        Returns:
            The dual value of the specified variable in the solution.
        """
        return Highs.internal_get_value(super().getSolution().col_dual, var)

    @overload
    def variableDuals(self, idxs: int | Integral | highs_var) -> float: ...

    @overload
    def variableDuals(self, idxs: highs_linear_expression) -> float | bool: ...

    @overload
    def variableDuals(self, idxs: Mapping[Any, int | Integral | highs_var | highs_cons]) -> Mapping[Any, float]: ...

    @overload
    def variableDuals(self, idxs: Mapping[Any, Any]) -> Mapping[Any, Any]: ...

    @overload
    def variableDuals(self, idxs: Sequence[Any] | np.ndarray[Any, np.dtype[Any]]) -> np.ndarray[Any, np.dtype[np.float64]]: ...

    def variableDuals(
        self,
        idxs: HighspyIndexCollectionTypes,
    ):
        """
        Retrieves the dual values of multiple variables in the solution.

        Args:
            idxs: A collection of highs_var objects representing the variables. Can be a Mapping (e.g., dict) where keys are variable names and values are highs_var objects, or an iterable of highs_var objects.

        Returns:
            If idxs is a Mapping, returns a dict where keys are the same keys from the input idxs and values are the dual values of the corresponding variables. If idxs is an iterable, returns a list of dual values for the variables.
        """
        return Highs.internal_get_value(super().getSolution().col_dual, idxs)

    def allVariableDuals(self):
        """
        Retrieves the dual values of all variables in the solution.

        Returns:
            A list of dual values for all variables in the solution.
        """
        return super().getSolution().col_dual

    @overload
    def constrValue(self, con: int | Integral | highs_cons) -> float: ...

    @overload
    def constrValue(self, con: highs_linear_expression) -> float | bool: ...

    @overload
    def constrValue(self, con: Mapping[Any, int | Integral | highs_cons]) -> Mapping[Any, float]: ...

    @overload
    def constrValue(self, con: Mapping[Any, Any]) -> Mapping[Any, Any]: ...

    @overload
    def constrValue(self, con: Sequence[Any] | np.ndarray[Any, np.dtype[Any]]) -> np.ndarray[Any, np.dtype[np.float64]]: ...

    def constrValue(
        self,
        con: HighspyIndexCollectionTypes,
    ):
        """
        Retrieves the value of a specific constraint in the solution.

        Args:
            con: A highs_con object representing the constraint.

        Returns:
            The value of the specified constraint in the solution.
        """
        return Highs.internal_get_value(super().getSolution().row_value, con)

    @overload
    def constrValues(self, cons: int | Integral | highs_cons) -> float: ...

    @overload
    def constrValues(self, cons: highs_linear_expression) -> float | bool: ...

    @overload
    def constrValues(self, cons: Mapping[Any, int | Integral | highs_cons]) -> Mapping[Any, float]: ...

    @overload
    def constrValues(self, cons: Mapping[Any, Any]) -> Mapping[Any, Any]: ...

    @overload
    def constrValues(self, cons: Sequence[Any] | np.ndarray[Any, np.dtype[Any]]) -> np.ndarray[Any, np.dtype[np.float64]]: ...

    def constrValues(
        self,
        cons: HighspyIndexCollectionTypes,
    ):
        """
        Retrieves the values of multiple constraints in the solution.

        Args:
            cons: A collection of highs_con objects representing the constraints. Can be a Mapping (e.g., dict) where keys are constraint names and values are highs_con objects, or an iterable of highs_con objects.

        Returns:
            If cons is a Mapping, returns a dict where keys are the same keys from the input cons and values are the solution values of the corresponding constraints. If cons is an iterable, returns a list of solution values for the constraints.
        """
        return Highs.internal_get_value(super().getSolution().row_value, cons)

    def allConstrValues(self):
        """
        Retrieves the values of all constraints in the solution.

        Returns:
            A list of values for all constraints in the solution.
        """
        return super().getSolution().row_value

    @overload
    def constrDual(self, con: int | Integral | highs_cons) -> float: ...

    @overload
    def constrDual(self, con: highs_linear_expression) -> float | bool: ...

    @overload
    def constrDual(self, con: Mapping[Any, int | Integral | highs_cons]) -> Mapping[Any, float]: ...

    @overload
    def constrDual(self, con: Mapping[Any, Any]) -> Mapping[Any, Any]: ...

    @overload
    def constrDual(self, con: Sequence[Any] | np.ndarray[Any, np.dtype[Any]]) -> np.ndarray[Any, np.dtype[np.float64]]: ...

    def constrDual(
        self,
        con: HighspyIndexCollectionTypes,
    ):
        """
        Retrieves the dual value of a specific constraint in the solution.

        Args:
            con: A highs_con object representing the constraint.

        Returns:
            The dual value of the specified constraint in the solution.
        """
        return Highs.internal_get_value(super().getSolution().row_dual, con)

    @overload
    def constrDuals(self, cons: int | Integral | highs_cons) -> float: ...

    @overload
    def constrDuals(self, cons: highs_linear_expression) -> float | bool: ...

    @overload
    def constrDuals(self, cons: Mapping[Any, int | Integral | highs_cons]) -> Mapping[Any, float]: ...

    @overload
    def constrDuals(self, cons: Mapping[Any, Any]) -> Mapping[Any, Any]: ...

    @overload
    def constrDuals(self, cons: Sequence[Any] | np.ndarray[Any, np.dtype[Any]]) -> np.ndarray[Any, np.dtype[np.float64]]: ...

    def constrDuals(
        self,
        cons: HighspyIndexCollectionTypes,
    ):
        """
        Retrieves the dual values of multiple constraints in the solution.

        Args:
            cons: A collection of highs_con objects representing the constraints. Can be a Mapping (e.g., dict) where keys are constraint names and values are highs_con objects, or an iterable of highs_con objects.

        Returns:
            If cons is a Mapping, returns a dict where keys are the same keys from the input cons and values are the dual values of the corresponding constraints. If cons is an iterable, returns a list of dual values for the constraints.
        """
        return Highs.internal_get_value(super().getSolution().row_dual, cons)

    def allConstrDuals(self):
        """
        Retrieves the dual values of all constraints in the solution.

        Returns:
            A list of dual values for all constraints in the solution.
        """
        return super().getSolution().row_dual

    def addVariable(
        self,
        lb: float = 0,
        ub: float = kHighsInf,
        obj: float = 0.0,
        type: HighsVarType = HighsVarType.kContinuous,
        name: str | None = None,
    ):
        """
        Adds a variable to the model.

        Args:
            lb: Lower bound of the variable (default is 0).
            ub: Upper bound of the variable (default is infinity).
            obj: Objective coefficient of the variable (default is 0).
            type: Type of the variable (continuous, integer; default is continuous).
            name: Optional name for the variable.

        Returns:
            A highs_var object representing the added variable.
        """
        status = super().addCol(obj, lb, ub, 0, np.empty(0, dtype=np.int32), np.empty(0, np.float64))

        if status != HighsStatus.kOk:
            raise HighsStatusError("Failed to add variable to the model.", status)

        var = highs_var(self.numVariables - 1, self)

        if type != HighsVarType.kContinuous:
            super().changeColIntegrality(var.index, type)

        if name is not None:
            super().passColName(var.index, name)

        return var

    @overload
    def addVariables(
        self,
        *nvars: int,
        out_array: Literal[True] = ...,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> HighspyArray: ...

    @overload
    def addVariables(
        self,
        *nvars: int,
        out_array: Literal[False],
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> dict[Any, highs_var]: ...

    @overload
    def addVariables(
        self,
        *nvars: Mapping[Any, Any] | Sequence[Any],
        out_array: Literal[False] = ...,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> dict[Any, highs_var]: ...

    @overload
    def addVariables(
        self,
        *nvars: Mapping[Any, Any] | Sequence[Any],
        out_array: Literal[True],
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> HighspyArray: ...

    @overload
    def addVariables(
        self,
        *nvars: int | Mapping[Any, Any] | Sequence[Any],
        out_array: bool | None = ...,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> dict[Any, highs_var] | HighspyArray | None: ...

    def addVariables(
        self,
        *nvars: int | Mapping[Any, Any] | Sequence[Any],
        out_array: bool | None = None,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> dict[Any, highs_var] | HighspyArray | None:
        """
        Adds multiple variables to the model.

        Args:
            *args: A sequence of variables to be added. Can be a collection of scalars or indices (or mix).

            **kwargs: Optional keyword arguments.  Can be scalars, arrays, or mappings.
                lb: Lower bound of the variables (default is 0).
                ub: Upper bound of the variables (default is infinity).
                obj: Objective coefficient of the variables (default is 0).
                type: Type of the variables (continuous, integer; default is continuous).
                name: A collection of names for the variables (list or mapping).
                name_prefix: Prefix for the variable names.  Constructed name will be name_prefix + index.
                out_array: Return an array of highs_var objects instead of a dictionary.

        Returns:
            A highs_var collection (array or dictionary) representing the added variables.
        """
        if len(nvars) == 0:
            return None

        if out_array is not None and not isinstance(out_array, bool):
            raise TypeError(f"out_array expected bool or None, got {type(out_array).__name__}")

        # if all nvars are scalars, we can assume they are the dimensions
        shape = [n for n in nvars if isinstance(n, int)]

        expanded = [range(n) if isinstance(n, int) else n for n in nvars]
        indices: list[Any] = list(expanded[0] if len(expanded) == 1 else product(*expanded))  # unpack tuple if needed
        N = len(indices)

        if len(shape) != len(nvars):
            shape = [N]

        # parameter can be scalar, array, or mapping lookup (i.e., dictionary, custom class, etc.)
        # scalar: repeat for all N, array: use as is, lookup: convert to array using indices
        def ensure_real(x: Any | Mapping[Any, Any] | Sequence[Any]):
            if isinstance(x, (float, int)):
                return np.full(N, x, dtype=np.float64)

            elif isinstance(x, Mapping):
                mt: Mapping[Any, Any] = x

                if all(isinstance(v, (float, int)) for v in mt.values()):
                    m: Mapping[Any, float | int] = x
                    return np.fromiter((m[i] for i in indices), np.float64)

            elif isinstance(x, Sequence) and len(x) == N and all(isinstance(v, (float, int)) for v in x):
                return np.asarray(x, dtype=np.float64)

            raise HighsError("Invalid parameter.")

        def ensure_HighsVarType(x: Any | Mapping[Any, Any] | Sequence[Any]):
            if x == HighsVarType.kContinuous:
                return None

            elif isinstance(x, HighsVarType):
                return np.full(N, x, dtype=np.uint8)

            elif isinstance(x, Mapping):
                mt: Mapping[Any, Any] = x

                if all(isinstance(v, HighsVarType) for v in mt.values()):
                    m: Mapping[Any, HighsVarType] = x
                    return np.fromiter((m[i] for i in indices), np.uint8)

            elif isinstance(x, Sequence) and len(x) == N and all(isinstance(v, HighsVarType) for v in x):
                return np.asarray(x, dtype=np.uint8)

            raise HighsError("Invalid parameter.")

        def ensure_optional_str(x: Any | None):
            if x is None:
                return None
            elif isinstance(x, Sequence):
                mt: Sequence[Any] = x

                if len(mt) == N and all(isinstance(v, str) for v in mt):
                    m: Sequence[str] = mt
                    return m

            raise HighsError("Invalid parameter.")

        def ensure_str_or_none(x: Any) -> str | None:
            if x is None or isinstance(x, str):
                return x
            else:
                raise HighsError("Invalid parameter.")

        lb = ensure_real(kwargs.get("lb", 0.0))
        ub = ensure_real(kwargs.get("ub", kHighsInf))
        obj = ensure_real(kwargs.get("obj", 0))
        vartype = ensure_HighsVarType(kwargs.get("type", HighsVarType.kContinuous))
        name_prefix = ensure_str_or_none(kwargs.get("name_prefix", None))
        name = ensure_optional_str(kwargs.get("name", None))
        if out_array is None:
            out_array = all(isinstance(n, int) for n in nvars)

        start_idx = self.numVariables
        idx = np.arange(start_idx, start_idx + N, dtype=np.int32)
        status = super().addCols(
            N,
            obj,
            lb,
            ub,
            0,
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.float64),
        )

        if status != HighsStatus.kOk:
            raise HighsStatusError("Failed to add columns to the model.", status)

        # only set integrality if we have non-continuous variables
        if vartype is not None:
            super().changeColsIntegrality(N, idx, vartype)

        if name or name_prefix:
            # Changed to fix #2887 names = name or [f"{name_prefix}{i}" for i in indices]
            names = name or [f"{name_prefix}{i}".replace(" ", "") for i in indices]
            for i, n in zip(idx, names):
                super().passColName(int(i), str(n))

        return (
            HighspyArray(np.asarray([highs_var(int(i), self) for i in idx]).reshape(shape), self)
            if out_array
            else {index: highs_var(int(i), self) for index, i in zip(indices, idx)}
        )

    @overload
    def addIntegrals(
        self,
        *nvars: int,
        out_array: bool | None = ...,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> HighspyArray: ...

    @overload
    def addIntegrals(
        self,
        *nvars: Mapping[Any, Any] | Sequence[Any],
        out_array: Literal[False] = ...,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> dict[Any, highs_var]: ...

    @overload
    def addIntegrals(
        self,
        *nvars: Mapping[Any, Any] | Sequence[Any],
        out_array: Literal[True],
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> HighspyArray: ...

    @overload
    def addIntegrals(
        self,
        *nvars: int | Mapping[Any, Any] | Sequence[Any],
        out_array: bool | None = ...,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> dict[Any, highs_var] | HighspyArray | None: ...

    def addIntegrals(
        self,
        *nvars: int | Mapping[Any, Any] | Sequence[Any],
        out_array: bool | None = None,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ):
        """
        Alias for the addVariables method, for integer variables.
        """
        kwargs.setdefault("type", HighsVarType.kInteger)
        return self.addVariables(*nvars, out_array=out_array, **kwargs)

    @overload
    def addBinaries(
        self,
        *nvars: int,
        out_array: bool | None = ...,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> HighspyArray: ...

    @overload
    def addBinaries(
        self,
        *nvars: Mapping[Any, Any] | Sequence[Any],
        out_array: Literal[False] = ...,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> dict[Any, highs_var]: ...

    @overload
    def addBinaries(
        self,
        *nvars: Mapping[Any, Any] | Sequence[Any],
        out_array: Literal[True],
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> HighspyArray: ...

    @overload
    def addBinaries(
        self,
        *nvars: int | Mapping[Any, Any] | Sequence[Any],
        out_array: bool | None = ...,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ) -> dict[Any, highs_var] | HighspyArray | None: ...

    def addBinaries(
        self,
        *nvars: int | Mapping[Any, Any] | Sequence[Any],
        out_array: bool | None = None,
        **kwargs: Any | HighsVarType | Mapping[Any, Any] | Sequence[Any],
    ):
        """
        Alias for the addVariables method, for binary variables.
        """
        kwargs.setdefault("lb", 0)
        kwargs.setdefault("ub", 1)
        kwargs.setdefault("type", HighsVarType.kInteger)

        return self.addVariables(*nvars, out_array=out_array, **kwargs)

    def addIntegral(self, lb: float = 0.0, ub: float = kHighsInf, obj: float = 0.0, name: str | None = None):
        """
        Alias for the addVariable method, for integer variables.
        """
        return self.addVariable(lb, ub, obj, HighsVarType.kInteger, name)

    def addBinary(self, obj: float = 0.0, name: str | None = None):
        """
        Alias for the addVariable method, for binary variables.
        """
        return self.addVariable(0, 1, obj, HighsVarType.kInteger, name)

    def deleteVariable(
        self,
        var_or_index: int | Integral | highs_var | HighspyArrayItemTypes,
        *args: Mapping[Any, highs_var] | Iterable[highs_var | HighspyArrayItemTypes] | highs_var | HighspyArray | HighspyArrayItemTypes,
    ):
        """
        Deletes a variable from the model and updates the indices of subsequent variables in provided collections.

        Args:
            var_or_index: A highs_var object or an index representing the variable to be deleted.
            *args: Optional collections (lists, dicts, etc.) of highs_var objects whose indices need to be updated.
        """
        # Determine the index of the variable to delete
        index = int(var_or_index)

        # Delete the variable from the model if it exists
        if index < self.numVariables:
            super().deleteVars(1, [index])

        # Update the indices of variables in the provided collections
        for collection in args:
            if isinstance(collection, Mapping):
                mt: Mapping[Any, highs_var] = collection

                # Update indices in a dictionary of variables
                for var in mt.values():
                    if var.index > index:
                        var.index -= 1
                    elif var.index == index:
                        var.index = -1

            elif isinstance(collection, HighspyArray):
                for i in collection:
                    if isinstance(i, highs_var):
                        if i.index > index:
                            i.index -= 1
                        elif i.index == index:
                            i.index = -1

            elif isinstance(collection, Iterable):
                # Update indices in an iterable of variables
                for var in collection:
                    if isinstance(var, highs_var):
                        if var.index > index:
                            var.index -= 1
                        elif var.index == index:
                            var.index = -1

            # If the collection is a single highs_var object, check and update if necessary
            elif isinstance(collection, highs_var):
                if collection.index > index:
                    collection.index -= 1
                elif collection.index == index:
                    collection.index = -1

    def getVariables(self) -> list[highs_var]:
        """
        Retrieves all variables in the model.

        Returns:
            A list of highs_var objects, each representing a variable in the model.
        """
        return [highs_var(i, self) for i in range(self.numVariables)]

    @property
    def inf(self) -> float:
        """
        Represents infinity in the context of the solver.

        Returns:
            The value used to represent infinity.
        """
        return kHighsInf

    @property
    def numVariables(self) -> int:
        """
        Gets the number of variables in the model.

        Returns:
            The number of variables.
        """
        return super().getNumCol()

    @property
    def numConstrs(self) -> int:
        """
        Gets the number of constraints in the model.

        Returns:
            The number of constraints.
        """
        return super().getNumRow()

    #
    # add constraints
    #
    def addConstr(self, expr: highs_linear_expression, name: str | None = None) -> highs_cons:
        """
        Adds a constraint to the model.

        Args:
            expr: A highs_linear_expression to be added.
            name: Optional name of the constraint.

        Returns:
            A highs_cons object representing the added constraint.
        """
        con = self.__addRow(expr, self.numConstrs)

        if name is not None:
            super().passRowName(con.index, name)

        return con

    @overload
    def addConstrs(
        self,
        *args: highs_linear_expression,
        **kwargs: str | Sequence[str] | None,
    ) -> list[highs_cons]: ...

    @overload
    def addConstrs(
        self,
        *args: Mapping[Any, highs_linear_expression],
        **kwargs: str | Sequence[str] | None,
    ) -> dict[Any, highs_cons]: ...

    @overload
    def addConstrs(
        self,
        *args: Iterable[highs_linear_expression],
        **kwargs: str | Sequence[str] | None,
    ) -> list[highs_cons]: ...

    @overload
    def addConstrs(
        self,
        *args: HighspyArray,
        **kwargs: str | Sequence[str] | None,
    ) -> list[highs_cons]: ...

    def addConstrs(
        self,
        *args: highs_linear_expression | Iterable[highs_linear_expression] | HighspyArray,
        **kwargs: str | Sequence[str] | None,
    ):
        """
        Adds multiple constraints to the model.

        Args:
            *args: A sequence of highs_linear_expression to be added.

            **kwargs: Optional keyword arguments.
                name_prefix: Prefix for the constraint names.  Constructed name will be name_prefix + index.
                name: A collection of names for the constraints (list or mapping).

        Returns:
            A highs_con collection array representing the added constraints.
        """
        name_prefix = kwargs.get("name_prefix", None)
        name = kwargs.get("name", None)

        # unpack generator if needed
        generator = args[0] if len(args) == 1 and isinstance(args[0], Iterable) else args
        initial_rows = self.numConstrs

        cons: dict[Any, highs_cons] | list[highs_cons]

        try:
            if isinstance(generator, Mapping):
                mt: Mapping[Any, highs_linear_expression] = generator
                cons = {key: self.__addRow(expr, initial_rows + count) for count, (key, expr) in enumerate(mt.items())}
            else:
                it: Iterable[highs_linear_expression] = cast(Iterable[highs_linear_expression], generator)
                cons = [self.__addRow(expr, initial_rows + count) for count, expr in enumerate(it)]

            # TODO: Mapping support with constraint names can be improved, e.g., by allowing a name collection to be passed
            if name or name_prefix:
                names = name or [f"{name_prefix}{n}" for n in range(self.numConstrs - initial_rows)]

                for c, n in zip(range(initial_rows, self.numConstrs), names):
                    super().passRowName(int(c), str(n))

        except Exception:
            # rollback model if error - remove any constraints that were added
            status = super().deleteRows(
                self.numConstrs - initial_rows,
                np.arange(initial_rows, self.numConstrs, dtype=np.int32),
            )

            if status != HighsStatus.kOk:
                raise HighsStatusError("Failed to rollback model after failure.  Model might be in a undeterminate state.", status)
            else:
                raise

        return cons

    def __addRow(self, expr: highs_linear_expression, idx: int) -> highs_cons:
        """
        Internal method to add a constraint to the model.
        """
        if expr.bounds is not None:
            idxs, vals = expr.unique_elements()  # if we have duplicate variables, add the vals
            status = super().addRow(expr.bounds[0], expr.bounds[1], len(idxs), idxs, vals)

            if status != HighsStatus.kOk:
                raise HighsStatusError("Error adding constraint to the model.", status)

            return highs_cons(idx, self)
        else:
            raise HighsError("Constraint bounds must be set via comparison (>=,==,<=).")

    def expr(
        self,
        optional: HighspyLinearExpressionInputTypes | None = None,
    ) -> highs_linear_expression:
        """
        Creates a new highs_linear_expression object.

        Returns:
            A highs_linear_expression object.
        """
        return highs_linear_expression(optional)

    def getExpr(self, cons: int | Integral | highs_cons) -> highs_linear_expression:
        """
        Retrieves the highs_linear_expression of a constraint.

        Args:
            cons: A highs_con object or index representing the constraint.

        Returns:
            A highs_linear_expression object representing the expression of the constraint.
        """
        status, lb, ub, _nnz = super().getRow(int(cons))  # type: ignore

        if status != HighsStatus.kOk:
            raise HighsStatusError("Error retrieving constraint expression.", status)

        status, idx, val = super().getRowEntries(int(cons))

        if status != HighsStatus.kOk:
            raise HighsStatusError("Error retrieving constraint expression entries.", status)

        expr = highs_linear_expression()
        expr.bounds = (lb, ub)
        expr.idxs = list(idx)
        expr.vals = list(val)
        return expr

    def chgCoeff(self, cons: highs_cons | int | Integral, var: highs_var | int | Integral, val: float):
        """
        Changes the coefficient of a variable in a constraint.

        Args:
            cons: A highs_con object representing the constraint.
            var: A highs_var object representing the variable.
            val: The new coefficient value for the variable in the constraint.
        """
        super().changeCoeff(int(cons), int(var), val)

    def getConstrs(self) -> list[highs_cons]:
        """
        Retrieves all constraints in the model.

        Returns:
            A list of highs_cons objects, each representing a constraint in the model.
        """
        return [highs_cons(i, self) for i in range(self.numConstrs)]

    def removeConstr(
        self,
        cons_or_index: highs_cons | int | Integral,
        *args: Mapping[Any, highs_cons] | Sequence[highs_cons] | highs_cons,
    ):
        """
        Removes a constraint from the model and updates the indices of subsequent constraints in provided collections.

        Args:
            cons_or_index: A highs_cons object or an index representing the constraint to be removed.
            *args: Optional collections (lists, dicts, etc.) of highs_cons objects whose indices need to be updated after the removal.
        """
        # Determine the index of the constraint to delete
        index = int(cons_or_index)

        # Delete the variable from the model if it exists
        if index < self.numConstrs:
            status = super().deleteRows(1, np.asarray([index], dtype=np.int32))

            if status != HighsStatus.kOk:
                raise HighsStatusError("Failed to delete constraint from the model.", status)

            # Update the indices of constraints in the provided collections
            for collection in args:
                if isinstance(collection, Mapping):
                    mt: Mapping[Any, highs_cons] = collection

                    # Update indices in a dictionary of constraints
                    for con in mt.values():
                        if con.index > index:
                            con.index -= 1
                        elif con.index == index:
                            con.index = -1

                elif isinstance(collection, Sequence):
                    # Update indices in an iterable of constraints
                    for con in collection:
                        if con.index > index:
                            con.index -= 1
                        elif con.index == index:
                            con.index = -1

                # If the collection is a single highs_cons object, check and update if necessary
                elif collection.index > index:
                    collection.index -= 1

                elif collection.index == index:
                    collection.index = -1

    def setMinimize(self):
        """
        Sets the objective sense of the model to minimization.
        """
        super().changeObjectiveSense(ObjSense.kMinimize)

    def setMaximize(self):
        """
        Sets the objective sense of the model to maximization.
        """
        super().changeObjectiveSense(ObjSense.kMaximize)

    def setInteger(
        self, var_or_collection: highs_var | int | HighspyArrayItemTypes | Iterable[highs_var | int | HighspyArrayItemTypes] | HighspyArray
    ):
        """
        Sets a variable/collection to integer.

        Args:
            var_or_collection: A highs_var object/collection representing the variable to be set as integer.
        """
        if isinstance(var_or_collection, HighspyArray):
            idx = var_or_collection.idx()
            super().changeColsIntegrality(len(idx), idx, np.full(len(idx), HighsVarType.kInteger, dtype=np.uint8))
        elif isinstance(var_or_collection, Iterable):
            idx = np.fromiter(map(int, var_or_collection), dtype=np.int32)
            super().changeColsIntegrality(len(idx), idx, np.full(len(idx), HighsVarType.kInteger, dtype=np.uint8))
        else:
            super().changeColIntegrality(int(var_or_collection), HighsVarType.kInteger)

    def setContinuous(
        self, var_or_collection: highs_var | int | HighspyArrayItemTypes | Iterable[highs_var | int | HighspyArrayItemTypes] | HighspyArray
    ):
        """
        Sets a variable/collection to continuous.

        Args:
            var_or_collection: A highs_var object/collection representing the variable to be set as continuous.
        """
        if isinstance(var_or_collection, HighspyArray):
            idx = var_or_collection.idx()
            super().changeColsIntegrality(len(idx), idx, np.full(len(idx), HighsVarType.kContinuous, dtype=np.uint8))
        elif isinstance(var_or_collection, Iterable):
            idx = np.fromiter(map(int, var_or_collection), dtype=np.int32)
            super().changeColsIntegrality(
                len(idx),
                idx,
                np.full(len(idx), HighsVarType.kContinuous, dtype=np.uint8),
            )
        else:
            super().changeColIntegrality(int(var_or_collection), HighsVarType.kContinuous)

    @staticmethod
    def idx(*args) -> np.ndarray[Any, np.dtype[np.int32]]:
        """Convert highs_var/highs_cons to a flat int32 index array.

        Can be called as:
            - ``h.idx(array)`` with a HighspyArray, numpy array, list, or tuple
            - ``h.idx(a, b, c)`` with individual highs_var or highs_cons objects

        Returns:
            A flat int32 numpy array of the underlying indices.
        """
        if len(args) == 1 and not isinstance(args[0], (highs_var, highs_cons)):
            return np.asarray(args[0]).ravel().astype(np.int32)
        return np.array(args, dtype=np.int32).ravel()

    @staticmethod
    def qsum(
        items: Iterable[HighspyArrayItemTypes] | np.ndarray[Any, np.dtype[np.object_]],
        initial: HighspyExpressionInputTypes | None = None,
    ) -> HighspyExpressionTypes:
        """
        Performs a faster sum for highs_linear_expressions.

        Args:
            items: A collection of highs_linear_expressions or highs_vars to be summed.
        """
        expr = highs_linear_expression(initial)

        if isinstance(items, np.ndarray):
            X: np.ndarray[Any, np.dtype[np.object_]] = items
            for v in X.flat:
                expr += cast(Union[highs_var, highs_linear_expression], v)
        else:
            for item in items:
                expr += item

        return expr

    ##
    ## Callback support, with optional user interrupt handling
    ##
    @staticmethod
    def __internal_callback(
        callback_type: cb.HighsCallbackType,
        message: str,
        data_out: cb.HighsCallbackOutput,
        data_in: cb.HighsCallbackInput | None,
        user_callback_data: Any,
    ):
        user_callback_data.callbacks[int(callback_type)].fire(callback_type, message, data_out, data_in)

    def enableCallbacks(self):
        """
        Enables callbacks, restarting them if they were previously enabled.
        """
        super().setCallback(Highs.__internal_callback, self)

        # restart callbacks if any exist
        for c in self.callbacks:
            if len(c.callbacks) > 0:
                self.startCallback(c.callback_type)

    def clearCallbacks(self):
        """
        Clears all callbacks.
        """
        for c in self.callbacks:
            c.clear()

    def disableCallbacks(self):
        """
        Disables all callbacks, but does not clear them.
        """
        status = super().setCallback(None, None)  # this will also stop all callbacks

        if status != HighsStatus.kOk:
            raise HighsStatusError("Failed to disable callbacks.", status)

    def cancelSolve(self):
        """
        If HandleUserInterrupt is enabled, this method will signal the solver to stop.
        """
        self.__solver_should_stop = True

    @property
    def HandleKeyboardInterrupt(self) -> bool:
        """
        Get/Set whether the solver should handle KeyboardInterrupt (i.e., cancel solve on Ctrl+C). Also enables/disables HandleUserInterrupt.
        """
        return self.__handle_keyboard_interrupt

    @HandleKeyboardInterrupt.setter
    def HandleKeyboardInterrupt(self, value: bool):
        self.__handle_keyboard_interrupt = value
        self.HandleUserInterrupt = value

    @property
    def HandleUserInterrupt(self) -> bool:
        """
        Get/Set whether the solver should handle user interrupts (i.e., cancel solve on user request)
        """
        return self.__handle_user_interrupt

    @HandleUserInterrupt.setter
    def HandleUserInterrupt(self, value: bool):
        # no change to value, so don't update the callback
        if self.__handle_user_interrupt == value:
            return

        self.__handle_user_interrupt = value

        if value:
            self.cbSimplexInterrupt += self.__user_interrupt_event
            self.cbIpmInterrupt += self.__user_interrupt_event
            self.cbPdlpInterrupt += self.__user_interrupt_event
            self.cbMipInterrupt += self.__user_interrupt_event
        else:
            self.cbSimplexInterrupt -= self.__user_interrupt_event
            self.cbIpmInterrupt -= self.__user_interrupt_event
            self.cbPdlpInterrupt -= self.__user_interrupt_event
            self.cbMipInterrupt -= self.__user_interrupt_event

    def __user_interrupt_event(self, e: HighsCallbackEvent):
        if self.__solver_should_stop:
            e.interrupt()

    # Callback descriptors support +=/-= syntax, e.g., h.cbLogging += my_callback
    class _callbackDescriptor:
        def __init__(self, callback_type: cb.HighsCallbackType):
            self.callback_type = callback_type

        def __get__(self, obj: Any, objtype: Any = None) -> Any:
            return self if obj is None else obj.callbacks[int(self.callback_type)]

        def __set__(self, obj: Any, value: Any) -> None:
            if obj.callbacks[int(self.callback_type)] is not value:
                raise HighsError("Cannot set callback directly.  Use .subscribe(callback) instead.")

    cbLogging: HighsCallback = _callbackDescriptor(cb.HighsCallbackType.kCallbackLogging)  # type: ignore[assignment]
    cbSimplexInterrupt: HighsCallback = _callbackDescriptor(cb.HighsCallbackType.kCallbackSimplexInterrupt)  # type: ignore[assignment]
    cbIpmInterrupt: HighsCallback = _callbackDescriptor(cb.HighsCallbackType.kCallbackIpmInterrupt)  # type: ignore[assignment]
    cbPdlpInterrupt: HighsCallback = _callbackDescriptor(cb.HighsCallbackType.kCallbackPdlpInterrupt)  # type: ignore[assignment]
    cbMipSolution: HighsCallback = _callbackDescriptor(cb.HighsCallbackType.kCallbackMipSolution)  # type: ignore[assignment]
    cbMipImprovingSolution: HighsCallback = _callbackDescriptor(cb.HighsCallbackType.kCallbackMipImprovingSolution)  # type: ignore[assignment]
    cbMipLogging: HighsCallback = _callbackDescriptor(cb.HighsCallbackType.kCallbackMipLogging)  # type: ignore[assignment]
    cbMipInterrupt: HighsCallback = _callbackDescriptor(cb.HighsCallbackType.kCallbackMipInterrupt)  # type: ignore[assignment]
    cbMipGetCutPool: HighsCallback = _callbackDescriptor(cb.HighsCallbackType.kCallbackMipGetCutPool)  # type: ignore[assignment]
    cbMipDefineLazyConstraints: HighsCallback = _callbackDescriptor(cb.HighsCallbackType.kCallbackMipDefineLazyConstraints)  # type: ignore[assignment]
    cbMipUserSolution: HighsCallback = _callbackDescriptor(cb.HighsCallbackType.kCallbackMipUserSolution)  # type: ignore[assignment]


##
## Callback support
##
class HighsCallbackEvent:
    __slots__ = ["callback_type", "data_in", "data_out", "message", "user_data"]

    def __init__(
        self,
        callback_type: cb.HighsCallbackType,
        message: str,
        data_out: cb.HighsCallbackOutput,
        data_in: cb.HighsCallbackInput | None,
        user_data: Any | None,
    ):
        self.callback_type = callback_type
        self.message = message
        self.data_out = data_out
        self.data_in = data_in
        self.user_data = user_data

    def interrupt(self, interrupt_value: bool = True):
        """
        Sets the user interrupt flag in the callback data.
        """
        if self.data_in is not None:
            self.data_in.user_interrupt = interrupt_value

    def val(
        self,
        var_expr: HighspyIndexCollectionTypes,
    ):
        """
        Gets the value(s) of a variable/index or expression in the callback solution.
        """
        return Highs.internal_get_value(self.data_out.mip_solution, var_expr)

    def cut(self, index: int):
        """
        Gets the cut pool for the given index.
        """
        cut = highs_linear_expression()

        if self.data_out and index >= 0 and index < self.data_out.cutpool_num_cut:
            start, end = self.data_out.cutpool_start[index : index + 2]
            cut.bounds = (self.data_out.cutpool_lower[index], self.data_out.cutpool_upper[index])
            cut.idxs = list(map(int, self.data_out.cutpool_index[start:end]))
            cut.vals = list(map(float, self.data_out.cutpool_value[start:end]))

        return cut

    @property
    def cuts(self):
        """
        Gets all cuts in the cut pool.
        """
        return [self.cut(i) for i in range(self.data_out.cutpool_num_cut)]


class HighsCallback:
    __slots__ = ["callback_type", "callbacks", "highs", "user_callback_data"]

    def __init__(self, callback_type: cb.HighsCallbackType, highs: Highs):
        self.callbacks: list[Callable[[HighsCallbackEvent], None]] = []
        self.user_callback_data: dict[Callable[[HighsCallbackEvent], None], Any] = {}
        self.callback_type = callback_type
        self.highs = proxy(highs)  # to avoid circular reference

    def subscribe(
        self,
        callback: Callable[[HighsCallbackEvent], None],
        user_data: Any | None = None,
    ):
        """
        Subscribes a callback to the event.

        Args:
            callback: The callback function to be executed.
            user_data: Optional user data to be passed to the callback.
        """
        if len(self.callbacks) == 0:
            status = self.highs.startCallback(self.callback_type)

            if status != HighsStatus.kOk:
                raise HighsStatusError("startCallback", status)

        if callback not in self.user_callback_data:
            self.callbacks.append(callback)
            self.user_callback_data[callback] = user_data

        return self

    def unsubscribe(self, callback: Callable[[HighsCallbackEvent], None]):
        """
        Unsubscribes a callback from the event.

        Args:
            callback: The callback function to be removed.
        """
        try:
            del self.user_callback_data[callback]
            self.callbacks.remove(callback)

            if len(self.callbacks) == 0:
                self.highs.stopCallback(self.callback_type)

        except KeyError:
            pass

        return self

    def unsubscribe_by_data(self, user_data: Any | None):
        """
        Unsubscribes a callback by user data.

        Args:
            user_data: The user data corresponding to the callback(s) to be removed.
        """
        callbacks_to_remove = [cb for cb, ud in self.user_callback_data.items() if ud == user_data]

        for callback in callbacks_to_remove:
            self.callbacks.remove(callback)
            del self.user_callback_data[callback]

        if len(self.callbacks) == 0:
            self.highs.stopCallback(self.callback_type)

        return self

    def __iadd__(self, callback: Callable[[HighsCallbackEvent], None]):
        return self.subscribe(callback)

    def __isub__(self, callback: Callable[[HighsCallbackEvent], None]):
        return self.unsubscribe(callback)

    def clear(self):
        """
        Unsubscribes all callbacks from the event.
        """
        self.callbacks = []
        self.user_callback_data = {}
        self.highs.stopCallback(self.callback_type)

    def fire(
        self,
        callback_type: cb.HighsCallbackType,
        message: str,
        data_out: cb.HighsCallbackOutput,
        data_in: cb.HighsCallbackInput,
    ):
        """
        Fires the event, executing all subscribed callbacks.
        """
        e = HighsCallbackEvent(callback_type, message, data_out, data_in, None)

        for fn in self.callbacks:
            e.user_data = self.user_callback_data.get(fn)
            fn(e)


class HighspyArray(ndarray_object_type):
    """
    A numpy array wrapper for highs_var/highs_linear_expression objects.

    This provides additional type information for static analysis, and also allows faster sum operations.
    """

    highs: Highs | None

    def __new__(cls, input_array: np.ndarray[Any, np.dtype[np.object_]], highs: Highs | None) -> Self:
        obj = cast(Self, np.asarray(input_array).view(cls))
        obj.highs = highs
        return obj

    def __array_finalize__(self, obj: Any | None):
        self.highs = getattr(obj, "highs", None)

    @overload  # type: ignore[override]
    def __getitem__(self, key: SupportsIndex | tuple[SupportsIndex, ...]) -> HighspyArrayItemTypes: ...  # type: ignore[overload-overlap]

    @overload
    def __getitem__(
        self,
        key: slice
        | Sequence[int]
        | np.ndarray[Any, np.dtype[np.integer[Any]]]
        | np.ndarray[Any, np.dtype[np.bool_]]
        | tuple[None | slice | SupportsIndex | np.ndarray[Any, np.dtype[Any]], ...],
    ) -> HighspyArray: ...

    @overload
    def __getitem__(self, key: Any) -> HighspyArray | HighspyArrayItemTypes: ...  # type: ignore[overload-overlap]

    def __getitem__(self, key: Any) -> HighspyArray | HighspyArrayItemTypes:  # type: ignore[override]
        return super().__getitem__(key)  # type: ignore[return-value]

    def __iter__(self) -> Iterator[HighspyArrayItemTypes]:  # type: ignore[override]
        return super().__iter__()  # type: ignore[return-value]

    def __ge__(self, other: Any) -> HighspyArray:  # type: ignore
        return cast(HighspyArray, np.greater_equal(self, other, dtype=np.object_))

    def __le__(self, other: Any) -> HighspyArray:  # type: ignore
        return cast(HighspyArray, np.less_equal(self, other, dtype=np.object_))

    def __eq__(self, other: Any) -> HighspyArray:  # type: ignore[override]  # noqa: PYI032
        return cast(HighspyArray, np.equal(self, other, dtype=np.object_))

    @overload  # type: ignore[override]
    def sum(self, axis: None = None, dtype: Any | None = None, out: None = ...) -> highs_linear_expression: ...

    @overload
    def sum(self, axis: Any, dtype: Any | None = None, out: HighspyArray = ...) -> HighspyArray: ...

    def sum(  # type: ignore[override]
        self,
        axis: int | None = None,
        dtype: Any | None = None,
        out: np.ndarray[Any, np.dtype[np.object_]] | None = None,
        **unused_kwargs: Any,
    ) -> HighspyArray | highs_linear_expression:
        if self.highs is not None:
            if axis is not None:
                return HighspyArray(np.apply_along_axis(self.highs.qsum, axis, self, initial=unused_kwargs.get("initial", None)), self.highs)
            else:
                return self.highs.qsum(self, unused_kwargs.get("initial", None))
        else:
            raise HighsError("Cannot sum without a Highs object.")

    def idx(self) -> np.ndarray[Any, np.dtype[np.int32]]:
        """Convert to a flat int32 index array for passing to the HiGHS C++ API.

        Each element's ``__index__`` method is called to extract its integer
        index (e.g., ``highs_var.index`` or ``highs_cons.index``).
        The result is always 1-D, regardless of the array's shape.

        Returns:
            A new flat int32 numpy array of the underlying indices.
        """
        return self.ravel().astype(np.int32)


# highs variable
class highs_var:
    """
    Variable index wrapper for HiGHS
    """

    __slots__ = ["highs", "index"]

    def __init__(self, i: int, highs: Highs):
        self.index = i
        self.highs = proxy(highs)  # to avoid circular reference

    def __repr__(self):
        return f"highs_var({self.index})"

    @property
    def name(self) -> str:
        return self.highs.variableName(self)

    @name.setter
    def name(self, value: str):
        self.highs.passColName(self.index, value)

    def __int__(self):
        return int(self.index)

    def __index__(self) -> int:
        return int(self.index)

    def __hash__(self):
        return int(self.index)

    def __neg__(self):
        expr = highs_linear_expression()
        expr.idxs = [self.index]
        expr.vals = [-1.0]
        return expr

    def __add__(self, other: float | highs_var | highs_linear_expression):
        expr = highs_linear_expression(self)
        expr += other
        return expr

    def __radd__(self, other: float | highs_var | highs_linear_expression):
        expr = highs_linear_expression(self)
        expr += other
        return expr

    def __mul__(self, other: float | highs_var | highs_linear_expression):
        expr = highs_linear_expression(self)
        expr *= other
        return expr

    def __rmul__(self, other: float | highs_var | highs_linear_expression):
        expr = highs_linear_expression(self)
        expr *= other
        return expr

    def __rsub__(self, other: float | highs_var | highs_linear_expression):
        expr = highs_linear_expression(other)
        expr -= self
        return expr

    def __sub__(self, other: float | highs_var | highs_linear_expression):
        expr = highs_linear_expression(self)
        expr -= other
        return expr

    # self <= other
    def __le__(self, other: float | highs_var | highs_linear_expression):
        if isinstance(other, highs_linear_expression):
            return other.__ge__(self)
        else:
            return highs_linear_expression(self).__le__(other)

    # self == other
    @overload  # type: ignore[override]
    def __eq__(self, other: None) -> bool: ...  # type: ignore[overload-overlap]

    @overload
    def __eq__(self, other: HighspyLinearExpressionInputTypes) -> highs_linear_expression: ...  # type: ignore[override]

    def __eq__(self, other: Any) -> bool | highs_linear_expression:  # type: ignore[override]  # noqa: PYI032
        if other is None:
            return True
        elif isinstance(other, highs_linear_expression):
            return other.__eq__(self)
        else:
            return highs_linear_expression(self).__eq__(other)

    # self != other
    def __ne__(self, other: Any | None) -> bool:  # type: ignore[override]
        if other is None:
            return True
        else:
            raise HighsError("Invalid comparison.")

    # self >= other
    def __ge__(self, other: float | highs_var | highs_linear_expression):
        if isinstance(other, highs_linear_expression):
            return other.__le__(self)
        else:
            return highs_linear_expression(self).__ge__(other)

    # self / scalar
    def __truediv__(self, other: float | highs_linear_expression):
        expr = highs_linear_expression(self)
        expr /= other
        return expr

    # scalar / self
    def __rtruediv__(self, other: float | highs_linear_expression):
        raise HighsError("Only division of a linear expression by a scalar is allowed.")


# highs constraint
class highs_cons:
    """
    Constraint index wrapper for HiGHS
    """

    __slots__ = ["highs", "index"]

    def __init__(self, i: int, highs: Highs):
        self.index = i
        self.highs = proxy(highs)  # to avoid circular reference

    def __repr__(self):
        return f"highs_cons({self.index})"

    def __int__(self):
        return int(self.index)

    def __index__(self) -> int:
        return int(self.index)

    def __hash__(self):
        return int(self.index)

    def expr(self) -> highs_linear_expression:
        """
        Retrieves the expression of the constraint.
        """
        return self.highs.getExpr(self)

    @property
    def name(self) -> str:
        status, name = self.highs.getRowName(self.index)

        if status != HighsStatus.kOk:
            raise HighsStatusError("Error retrieving constraint name.", status)
        return name

    @name.setter
    def name(self, value: str):
        self.highs.passRowName(self.index, value)


# highs constraint builder
#
# Note: we only allow LHS/RHS to be set once via comparisons (>=,==,<=), otherwise it gets confusing!
# e.g, for (0 <= x <= 1) <= 2, should this be:
#     0 <= x <= 1 (i.e., tighter bound, x <= 1 and x <= 2 implies x <= 1),
# or, 0 <= x <= 2 (i.e., last comparison overrides previous)?
#
# Throwing an error makes it obvious to the user. Note we can still set via addition,
# e.g., (x <= 1) + (y <= 5) to get x + y <= 6
#
#
# For chained comparisons, we throw an error if we have mismatched variables in the "bounds",
# e.g., x <= y <= 1.  This requires 2 constraints, x <= 1 and x <= y, and is not supported, whereas
#   x + 2 <= y <= x + 5 is supported, since we can easily rewrite this as 2 <= y - x <= 5.
#
# As such, trivial chaining is supported, e.g., lb <= expr <= ub, where lb and ub are numeric.
#
# Note: when dealing with inequalities (>=,==,<=) we need to decide which variables to move the LHS/RHS.
# For consistency, we:
# 1. Move variables to side with the most variables, e.g., x <= y + z  ->     0 <= y + z - x <= inf
#                                                      y + z >= x      ->     0 <= y + z - x <= inf
#                                                          x >= y + z  ->  -inf <= y + z - x <= 0
#                                                      y + z <= x      ->  -inf <= y + z - x <= 0
#                                                      y + z == x      ->     y + z - x == 0
#                                                          x == y + z  ->     y + z - x == 0
#
# 2. If equal, move to side without a constant,      e.g., y <= x + 2  ->  -inf <= y - x <= 2
#                                                      x + 2 >= y      ->  -inf <= y - x <= 2
#                                                      x + 2 <= y      ->     2 <= y - x <= inf
#                                                          y >= x + 2  ->     2 <= y - x <= inf
#                                                      y + 2 == x      ->     x - y == 2
#                                                          x == y + 2  ->     x - y == 2
#
# 3. If both have constants, move to the 'left',     e.g., x + 2 <= y + 3  ->  -inf <= x - y <=  1
#                                                          y + 3 >= x + 2  ->  -inf <= x - y <=  1
#                                                          x + 2 >= y + 3  ->  -inf <= y - x <= -1
#                                                          y + 3 <= x + 2  ->  -inf <= y - x <= -1
#                                                          x + 2 == y + 3  -> x - y ==  1
#                                                          y + 3 == x + 2  -> y - x == -1
# Hence:
#           6 <= x + y <= 8      ->  6 <= x + y     <= 8  #(1)
#       6 + x <= y     <= 8 + x  ->  6 <= y - x     <= 8  #(2)
#       6 + x <= y + 2 <= 8 + x  ->  4 <= y - x     <= 6  #(3)
#           x <= 6     <= x      ->  6 <= x         <= 6  #(1)
#           x <= y + z <= x + 5  ->  0 <= y + z - x <= 5  #(1)
class highs_linear_expression:
    """
    Linear constraint builder for HiGHS
    """

    __slots__ = ["bounds", "constant", "idxs", "vals"]

    @overload
    def __init__(self, other: None = None) -> None: ...

    @overload
    def __init__(self, other: float) -> None: ...

    @overload
    def __init__(self, other: highs_var) -> None: ...

    @overload
    def __init__(self, other: highs_linear_expression) -> None: ...

    def __init__(
        self,
        other: float | highs_var | highs_linear_expression | None = None,
    ):
        self.constant: float | None = None  # constant is only valid when bounds are None
        self.bounds: tuple[float, float] | None = None  # bounds are only valid when constant is None

        if other is None:
            self.idxs: list[int] = []
            self.vals: list[float] = []

        elif isinstance(other, highs_linear_expression):
            self.idxs = list(other.idxs)
            self.vals = list(other.vals)
            self.constant = other.constant
            self.bounds = other.bounds if other.bounds is not None else None

        elif isinstance(other, highs_var):
            self.idxs = [other.index]
            self.vals = [1.0]

        elif isinstance(other, (float, int)):
            self.idxs = []
            self.vals = []
            self.constant = float(other)

        else:
            raise HighsError("Unsupported type for linear expression initialization.")

    def simplify(self):
        """
        Simplifies the linear expression by combining duplicate variables.
        """
        copy = highs_linear_expression()
        idxs, vals = self.unique_elements()
        copy.idxs = idxs.tolist()
        copy.vals = vals.tolist()
        copy.bounds = self.bounds if self.bounds is not None else None
        copy.constant = self.constant
        return copy

    def copy(self):
        """
        Creates a copy of the linear expression.
        """
        return highs_linear_expression(self)

    def evaluate(
        self,
        values: Sequence[float] | np.ndarray[Any, np.dtype[np.float64]],
    ) -> float | bool:
        """
        Evaluates the linear expression given a solution array (values).
        """
        result = sum(v * values[c] for c, v in zip(self.idxs, self.vals)) + (self.constant or 0.0)
        return result if self.bounds is None else (self.bounds[0] <= result <= self.bounds[1])

    def __repr__(self):
        # display duplicate variables
        v = str.join("  ", [f"{c}_v{x}" for x, c in zip(self.idxs, self.vals)])

        if self.bounds is None:
            return f"{v}" + (f"  {self.constant}" if self.constant is not None else "")
        elif self.bounds[0] == self.bounds[1]:
            return f"{v} == {self.bounds[0] - (self.constant or 0.0)}"
        else:
            return f"{self.bounds[0]} <= {v} <= {self.bounds[1]}"

    def __str__(self):
        # display unique variables (values are totaled)
        idxs, vals = self.unique_elements()
        v = str.join("  ", [f"{c}_v{x}" for x, c in zip(idxs, vals)])

        if self.bounds is None:
            return f"{v}" + (f"  {self.constant}" if self.constant is not None else "")
        elif self.bounds[0] == self.bounds[1]:
            return f"{v} == {self.bounds[0] - (self.constant or 0.0)}"
        else:
            return f"{self.bounds[0]} <= {v} <= {self.bounds[1]}"

    # self != other
    def __ne__(self, other: Any | None) -> bool:  # type: ignore[override]
        if other is None:
            return True
        else:
            raise HighsError("Invalid comparison.")

    # self == other
    @overload  # type: ignore[override]
    def __eq__(self, other: None) -> bool: ...  # type: ignore[overload-overlap]

    @overload
    def __eq__(self, other: HighspyLinearExpressionInputTypes) -> highs_linear_expression: ...  # type: ignore[override]

    @overload
    def __eq__(self, other: Sequence[float | int]) -> highs_linear_expression: ...  # type: ignore[override]

    def __eq__(self, other: Any) -> bool | highs_linear_expression:  # type: ignore[override]  # noqa: PYI032
        if self.bounds is not None:
            raise HighsError("Bounds have already been set.")

        # self == c
        elif isinstance(other, (float, int)):
            copy = highs_linear_expression(self)
            copy.bounds = (
                float(other) - (self.constant or 0.0),
                float(other) - (self.constant or 0.0),
            )
            copy.constant = None
            return copy

        # self == other
        elif isinstance(other, highs_linear_expression):
            if other.bounds is not None:
                raise HighsError("Bounds have already been set.")

            copy = highs_linear_expression()

            # prefer most idxs, constant, 'left'
            if len(other.idxs) > len(self.idxs) or (len(other.idxs) == len(self.idxs) and other.constant is None and self.constant is not None):
                copy.idxs = other.idxs + self.idxs
                copy.vals = other.vals + [-v for v in self.vals]
                copy.bounds = (
                    (self.constant or 0.0) - (other.constant or 0.0),
                    (self.constant or 0.0) - (other.constant or 0.0),
                )
            else:
                copy.idxs = self.idxs + other.idxs
                copy.vals = self.vals + [-v for v in other.vals]
                copy.bounds = (
                    (other.constant or 0.0) - (self.constant or 0.0),
                    (other.constant or 0.0) - (self.constant or 0.0),
                )

            return copy

        # self == x
        elif isinstance(other, highs_var):
            copy = highs_linear_expression()

            if len(self.idxs) == 0 or len(self.idxs) == 1 and self.constant is not None:
                copy.idxs = [other.index] + self.idxs
                copy.vals = [1.0] + [-v for v in self.vals]
                copy.bounds = ((self.constant or 0.0), (self.constant or 0.0))
            else:
                copy.idxs = self.idxs + [other.index]
                copy.vals = self.vals + [-1.0]
                copy.bounds = (-(self.constant or 0.0), -(self.constant or 0.0))

            return copy

        # support expr == [lb, ub] --> lb <= expr <= ub
        elif hasattr(other, "__getitem__") and hasattr(other, "__len__") and len(other) == 2:
            if not (isinstance(other[0], (float, int)) and isinstance(other[1], (float, int))):
                raise HighsError("Provided bounds were not valid numbers.")

            copy = highs_linear_expression(self)
            copy.bounds = (
                float(other[0]) - (copy.constant or 0.0),
                float(other[1]) - (copy.constant or 0.0),
            )
            copy.constant = None
            return copy

        else:
            raise HighsError("Unknown comparison.")

    # self <= other
    def __le__(self, other: float | highs_var | highs_linear_expression):
        if self.bounds is not None:
            raise HighsError("Bounds have already been set.")

        elif self.__is_active_chain():
            other = other if isinstance(other, highs_linear_expression) else highs_linear_expression(other)
            order = self.__get_chain(other, False)  # [self, LHS, inner, RHS, other], ignores None values

            # inner <= (self == RHS) <= other
            # LHS <= (self == inner) <= other
            if self.__is_equal_except_bounds(order[2]):
                return self.__compose_chain(*order[1:])

            # self <= (other == inner) <= RHS
            # self <= (other == LHS) <= inner
            elif other.__is_equal_except_bounds(order[1]):
                return self.__compose_chain(*order[:-1])

        self.__reset_chain(self, other, None)

        # self <= c
        if isinstance(other, (float, int)):
            copy = highs_linear_expression(self)
            copy.bounds = (-kHighsInf, float(other) - (copy.constant or 0.0))
            copy.constant = None
            return copy

        # self <= other
        elif isinstance(other, highs_linear_expression):
            if other.bounds is None:
                copy = highs_linear_expression()

                # prefer most idxs, constant, 'left'
                if len(other.idxs) > len(self.idxs) or (len(other.idxs) == len(self.idxs) and other.constant is None and self.constant is not None):
                    copy.idxs = other.idxs + self.idxs
                    copy.vals = other.vals + [-v for v in self.vals]
                    copy.bounds = (
                        (self.constant or 0.0) - (other.constant or 0.0),
                        kHighsInf,
                    )
                else:
                    copy.idxs = self.idxs + other.idxs
                    copy.vals = self.vals + [-v for v in other.vals]
                    copy.bounds = (
                        -kHighsInf,
                        (other.constant or 0.0) - (self.constant or 0.0),
                    )

                return copy
            else:
                raise HighsError("Bounds have already been set.")

        # self <= x
        elif isinstance(other, highs_var):  # other is highs_var
            copy = highs_linear_expression()

            if len(self.idxs) == 0 or len(self.idxs) == 1 and self.constant is not None:
                copy.idxs = [other.index] + self.idxs
                copy.vals = [1.0] + [-v for v in self.vals]
                copy.bounds = ((self.constant or 0.0), kHighsInf)
            else:
                copy.idxs = self.idxs + [other.index]
                copy.vals = self.vals + [-1.0]
                copy.bounds = (-kHighsInf, -(self.constant or 0.0))

            return copy
        else:
            raise HighsError("Unsupported type for comparison.")

    # other <= self
    def __ge__(self, other: float | highs_var | highs_linear_expression):
        if self.bounds is not None:
            raise HighsError("Bounds have already been set.")

        elif self.__is_active_chain():
            other = other if isinstance(other, highs_linear_expression) else highs_linear_expression(other)
            order = self.__get_chain(other, True)  # [other, LHS, inner, RHS, self], ignores None values

            # other <= (self == LHS) <= inner
            # other <= (self == inner) <= RHS
            if self.__is_equal_except_bounds(order[1]):
                return self.__compose_chain(*order[:-1])

            # LHS <= (other == inner) <= self
            # inner <= (other == RHS) <= self
            elif other.__is_equal_except_bounds(order[2]):
                return self.__compose_chain(*order[1:])

        self.__reset_chain(None, other, self)

        # c <= self
        if isinstance(other, (float, int)):
            copy = highs_linear_expression(self)
            copy.bounds = (float(other) - (self.constant or 0.0), kHighsInf)
            copy.constant = None
            return copy

        # other <= self
        elif isinstance(other, highs_linear_expression):
            if other.bounds is None:
                copy = highs_linear_expression()

                # prefer most idxs, constant, 'left'
                if len(self.idxs) > len(other.idxs) or (len(self.idxs) == len(other.idxs) and self.constant is None and other.constant is not None):
                    copy.idxs = self.idxs + other.idxs
                    copy.vals = self.vals + [-v for v in other.vals]
                    copy.bounds = (
                        (other.constant or 0.0) - (self.constant or 0.0),
                        kHighsInf,
                    )
                else:
                    copy.idxs = other.idxs + self.idxs
                    copy.vals = other.vals + [-v for v in self.vals]
                    copy.bounds = (
                        -kHighsInf,
                        (self.constant or 0.0) - (other.constant or 0.0),
                    )

                return copy
            else:
                raise HighsError("Bounds have already been set.")

        # x <= self
        elif isinstance(other, highs_var):  # other is highs_var
            copy = highs_linear_expression()

            if len(self.idxs) > 1:
                copy.idxs = self.idxs + [other.index]
                copy.vals = self.vals + [-1.0]
                copy.bounds = (-(self.constant or 0.0), kHighsInf)
            else:
                copy.idxs = [other.index] + self.idxs
                copy.vals = [1.0] + [-v for v in self.vals]
                copy.bounds = (-kHighsInf, (self.constant or 0.0))

            return copy
        else:
            raise HighsError("Unsupported type for comparison.")

    def __radd__(self, other: float | highs_var | highs_linear_expression):
        return self + other

    # (LHS <= self <= RHS) + (LHS <= other <= RHS)
    def __add__(self, other: float | highs_var | highs_linear_expression):
        copy = highs_linear_expression(self)
        copy += other
        return copy

    def __neg__(self):
        copy = highs_linear_expression()
        copy.idxs = list(self.idxs)
        copy.vals = [-v for v in self.vals]
        copy.constant = -self.constant if self.constant is not None else None

        if self.bounds is not None:
            copy.bounds = (-self.bounds[1], -self.bounds[0])

        return copy

    def __rmul__(self, other: float | highs_var | highs_linear_expression):
        return self * other

    def __mul__(self, other: float | highs_var | highs_linear_expression):
        copy = highs_linear_expression(self)
        copy *= other
        return copy

    # other - self
    def __rsub__(self, other: float | highs_var | highs_linear_expression):
        copy = highs_linear_expression(other)
        copy -= self
        return copy

    def __sub__(self, other: float | highs_var | highs_linear_expression):
        copy = highs_linear_expression(self)
        copy -= other
        return copy

    # support for typing, but return error
    def __int__(self):
        raise TypeError("Cannot convert to int")

    def unique_elements(self):
        """
        Collects unique variables and sums their corresponding values.  Keeps all values (including zeros).
        """
        n = len(self.idxs)
        if len(self.vals) < n:
            raise IndexError("Missing coefficient for a variable in the expression")
        groups = np.fromiter(self.idxs, dtype=np.int32, count=n)

        # For short rows a dictionary is faster than sorting arrays.
        if n <= 32:
            totals = {}
            for col, value in zip(groups.tolist(), self.vals):
                totals[col] = totals[col] + np.float64(value) if col in totals else float(value)
            cols = sorted(totals)
            return np.asarray(cols, dtype=np.int32), np.asarray([totals[i] for i in cols], dtype=np.float64)

        values = np.fromiter(self.vals, dtype=np.float64, count=n)

        # For long rows a range check can save a sort. Bound temporary storage
        # by the number of terms, even when the column indices are far apart.
        if n >= 1024:
            if (groups[1:] > groups[:-1]).all():
                return groups, values
            lo = int(groups.min())
            width = int(groups.max()) - lo + 1
            if width <= n:
                groups -= lo
                seen = np.zeros(width, dtype=bool)
                seen[groups] = True
                sums = self.__sum_by_group(groups, values)
                return np.flatnonzero(seen).astype(np.int32) + lo, sums[seen]

        # Keep the original summation order within each column, independent of the others.
        order = groups.argsort(kind="stable")
        groups = groups[order]
        values = values[order]
        starts = np.empty(n, dtype=bool)
        starts[0] = True
        np.not_equal(groups[1:], groups[:-1], out=starts[1:])
        if starts.all():
            return groups, values

        unique = groups[starts]
        # Count column changes from zero, reusing the sort buffer.
        starts[0] = False
        group_ids = starts.cumsum(dtype=np.intp, out=order)
        return unique, self.__sum_by_group(group_ids, values)

    @staticmethod
    def __sum_by_group(groups, values):
        # The labels are compact and zero-based. Accumulate each column independently.
        sums = np.bincount(groups, weights=values)
        if not np.isfinite(sums).all() or not values.all():
            # Respect NumPy's floating-point error settings and preserve negative zeros.
            sums.fill(-0.0)
            np.add.at(sums, groups, values)
        return sums

    def reduced_elements(self):
        """
        Similar to unique_elements, except keeps only non-zero values
        """
        vx, vl = self.unique_elements()
        zx = np.nonzero(vl)
        return vx[zx], vl[zx]

    ##
    ## mutable functions
    ##

    # (LHS <= self <= RHS) += (LHS <= other <= RHS)
    def __iadd__(self, other: float | highs_var | highs_linear_expression):
        if isinstance(other, highs_var):
            self.idxs.append(other.index)
            self.vals.append(1.0)
            return self

        elif isinstance(other, highs_linear_expression):
            if self.constant is not None and other.bounds is not None or self.bounds is not None and other.constant is not None:
                raise HighsError("""Cannot add a bounded constraint to a constraint with a constant, i.e., (lb <= expr1 <= ub) + (expr2 + c). 
                    Unsure of your intent. Did you want: lb + c <= expr1 + expr2 <= ub + c?  Try: (lb <= expr1 <= ub) + (expr2 == c) instead.""")

            self.idxs.extend(other.idxs)
            self.vals.extend(other.vals)

            if self.constant is not None or other.constant is not None:
                self.constant = (self.constant or 0.0) + (other.constant or 0.0)

            # (l1 <= expr1 <= u1) + (l2 <= expr2 <= u2)  -->  l1 + l2 <= expr1 + expr2 <= u1 + u2
            if self.bounds is not None and other.bounds is not None:
                self.bounds = (self.bounds[0] + other.bounds[0], self.bounds[1] + other.bounds[1])

            # (expr1) + (lb <= expr2 <= ub)  -->  lb <= expr1 + expr2 <= ub
            elif self.bounds is None and other.bounds is not None:
                self.bounds = other.bounds

            return self

        else:
            if self.bounds is not None:
                raise HighsError("""Cannot add a constant to a bounded constraint, i.e., (lb <= expr <= ub) + c. 
                    Unsure of your intent. Did you want: lb + c <= expr <= ub + c?  Try: (lb <= expr <= ub) + (highs_linear_expression() == c) instead.""")

            self.constant = float(other) + (self.constant or 0.0)
            return self

    def __isub__(self, other: float | highs_var | highs_linear_expression):
        if isinstance(other, highs_var):
            self.idxs.append(other.index)
            self.vals.append(-1.0)
            return self

        elif isinstance(other, highs_linear_expression):
            if self.constant is not None and other.bounds is not None or self.bounds is not None and other.constant is not None:
                raise HighsError("""Cannot subtract a bounded constraint to a constraint with a constant, i.e., (lb <= expr1 <= ub) - (expr2 + c). 
                    Unsure of your intent. Did you want: lb - c <= expr1 - expr2 <= ub - c?  Try: (lb <= expr1 <= ub) - (expr2 == c) instead.""")

            self.idxs.extend(other.idxs)
            self.vals.extend([-v for v in other.vals])

            if self.constant is not None or other.constant is not None:
                self.constant = (self.constant or 0.0) - (other.constant or 0.0)

            # (l1 <= expr1 <= u1) - (l2 <= expr2 <= u2)  -->  l1 - u2 <= expr1 - expr2 <= u1 - l2
            if self.bounds is not None and other.bounds is not None:
                self.bounds = (self.bounds[0] - other.bounds[1], self.bounds[1] - other.bounds[0])

            # expr1 - (lb <= expr2 <= ub)  -->  -ub <= expr1 - expr2 <= -lb
            elif self.bounds is None and other.bounds is not None:
                self.bounds = (-other.bounds[1], -other.bounds[0])

            return self

        else:
            if self.bounds is not None:
                raise HighsError("""Cannot subtract a constant to a bounded constraint, i.e., (lb <= expr <= ub) - c. 
                    Unsure of your intent. Did you want: lb - c <= expr <= ub - c?  Try: (lb <= expr <= ub) - (highs_linear_expression() == c) instead.""")

            self.constant = (self.constant or 0.0) - float(other)
            return self

    # expr / scalar
    def __truediv__(self, other: float | highs_linear_expression):
        copy = highs_linear_expression(self)
        copy /= other
        return copy

    # expr /= scalar
    def __itruediv__(self, other: float | highs_linear_expression):
        if isinstance(other, (float, int)):
            divisor = float(other)

        elif isinstance(other, highs_linear_expression) and other.idxs == [] and other.constant is not None:
            divisor = float(other.constant)

        else:
            raise HighsError("Only division by a scalar is allowed.")

        if divisor == 0:
            raise ZeroDivisionError("division by zero")

        return self.__imul__(1.0 / divisor)

    # scalar / expr
    def __rtruediv__(self, other: float | highs_var | highs_linear_expression):
        raise HighsError("Only division of a linear expression by a scalar is allowed.")

    def __imul__(self, other: float | highs_var | highs_linear_expression):
        if isinstance(other, (float, int)):
            scale = float(other)

        # other is a constant expression, so treat as a scalar
        elif isinstance(other, highs_linear_expression) and other.idxs == [] and other.constant is not None:
            scale = float(other.constant)
        else:
            scale = None

        if scale is not None:
            self.vals = [scale * v for v in self.vals]

            if self.constant is not None:
                self.constant *= scale

            if self.bounds is not None:
                # negative scale reverses bounds
                if scale >= 0:
                    self.bounds = (scale * self.bounds[0], scale * self.bounds[1])
                else:
                    self.bounds = (scale * self.bounds[1], scale * self.bounds[0])

            return self

        # self only has a constant, so treat as a scalar
        elif self.idxs == [] and self.constant is not None:
            scale = self.constant

            if isinstance(other, highs_linear_expression):
                self.idxs = other.idxs
                self.vals = [scale * v for v in other.vals]

                if other.constant is not None:
                    self.constant = other.constant * scale
                else:
                    self.constant = None

                if other.bounds is not None:
                    # negative scale reverses bounds
                    if scale >= 0:
                        self.bounds = (scale * other.bounds[0], scale * other.bounds[1])
                    else:
                        self.bounds = (scale * other.bounds[1], scale * other.bounds[0])

            elif isinstance(other, highs_var):
                self.idxs = [other.index]
                self.vals = [scale]
                self.constant = None

            else:
                raise HighsError("Unexpected parameters.")

            return self

        elif isinstance(other, highs_var):
            raise HighsError("Only linear expressions are allowed.")

        else:
            raise HighsError("Unexpected parameters.")

    # The following is needed to support chained comparison, i.e., lb <= expr <= ub. This is interpreted
    # as '__bool__(lb <= expr) and (expr <= ub)'; returning (expr <= ub), since __bool__(lb <= expr) == True.
    #
    # We essentially want to "rewrite" this as '(lb <= expr) <= ub', while keeping the expr instance immutable.
    # As a slight hack, we can use a shared (thread local) object to keep track of the chain.
    #
    # Whenever we perform an inequality, we first check if the current expression is part of a chain.
    # This inner '__chain' is set by __bool__(lb <= expr) and is reset after the inequality is evaluated.
    #
    # Two potential issues:
    #   1. It is possible to manually construct this sequence, e.g.,
    #         tmp = x0 + x1
    #         bool(tmp <= 10)
    #         print(5 <= tmp) # outputs: 5 <= 1.0_v0 + 1.0_v1 <= 10
    #         print(5 <= tmp) # outputs: 5 <= 1.0_v0 + 1.0_v1 <= inf : chain is broken
    #
    #      Note that:
    #         bool(tmp <= 10)
    #         tmp += x0 + x1  # changes tmp, so the chain is broken
    #         print(5 <= tmp) # outputs: 5 <= 2.0_v0 + 2.0_v1 <= inf
    #
    #   2. The chain might "break" if run within a debugger (on same thread), i.e., "watched debugger expressions"
    #      that evaluate any variant of highs_linear_expression inequalities.
    #
    # I believe these issues are low risk, the approach thread safe, and the performance/overhead is minimal.
    #
    __chain = local()

    # capture the chain
    def __bool__(self):
        # ignore equality constraints or expressions without bounds
        # a chain (lb <= expr <= ub) has intermediate bounds = (lb,  inf)
        #     and (ub >= expr >= lb) has intermediate bounds = (-inf, ub).
        #
        # equal bounds aren't possible unless lb = inf or ub = -inf (respectively),
        # additionally, we ignore the LHS expression of (lb == expr <= ub) and
        # (lb <= expr == ub) since those are not valid chains.
        highs_linear_expression.__chain.check = (
            self
            if self.bounds is not None and (self.bounds[0] != self.bounds[1] or (self.bounds[0] == kHighsInf or self.bounds[1] == -kHighsInf))
            else None
        )

        # take copies of the chain to avoid issues with mutable expressions
        LHS = getattr(highs_linear_expression.__chain, "left", None)
        EXR = getattr(highs_linear_expression.__chain, "inner", None)
        RHS = getattr(highs_linear_expression.__chain, "right", None)

        highs_linear_expression.__chain.left = highs_linear_expression(LHS) if LHS is not None else None
        highs_linear_expression.__chain.inner = highs_linear_expression(EXR) if EXR is not None else None
        highs_linear_expression.__chain.right = highs_linear_expression(RHS) if RHS is not None else None
        return True

    def __is_equal_except_bounds(self, other: highs_linear_expression) -> bool:
        return self.idxs == other.idxs and self.vals == other.vals and self.constant == other.constant

    def __is_active_chain(self):
        return getattr(highs_linear_expression.__chain, "check", None) is not None

    def __reset_chain(
        self,
        LHS: Any | None = None,
        inner: Any | None = None,
        RHS: Any | None = None,
    ) -> None:
        highs_linear_expression.__chain.check = None
        highs_linear_expression.__chain.left = LHS
        highs_linear_expression.__chain.inner = inner
        highs_linear_expression.__chain.right = RHS

    def __get_chain(self, other: highs_linear_expression, is_ge_than: bool):
        LHS = getattr(highs_linear_expression.__chain, "left", None)
        RHS = getattr(highs_linear_expression.__chain, "right", None)
        inner = getattr(highs_linear_expression.__chain, "inner", None)

        # assume (LHS is None) ^ (RHS is None) == 1, i.e., only LHS or RHS is set
        assert (LHS is None) ^ (RHS is None) == 1
        order = np.asarray([expr for expr in [other, LHS, inner, RHS, self] if expr is not None])

        if not is_ge_than:  # swap order for: self <= other
            order[0], order[-1] = order[-1], order[0]

        return order

    # left <= self <= right
    def __compose_chain(
        self,
        left: highs_linear_expression,
        inner: highs_linear_expression,
        right: highs_linear_expression,
    ):
        self.__reset_chain()
        assert not isinstance(inner, highs_linear_expression) or inner.bounds is None, "Bounds already set in chain comparison."

        # check to see if we have a valid chain, i.e., left.idxs "==" right.idxs
        # we can assume that left and right are both highs_linear_expression
        LHS_vars, LHS_vals = left.reduced_elements()
        RHS_vars, RHS_vals = right.reduced_elements()

        if not np.array_equal(LHS_vars, RHS_vars) or not np.array_equal(LHS_vals, RHS_vals):
            lhs_terms = " + ".join(f"{float(c)!r}*v{int(i)}" for i, c in zip(LHS_vars, LHS_vals)) or "no variables"
            rhs_terms = " + ".join(f"{float(c)!r}*v{int(i)}" for i, c in zip(RHS_vars, RHS_vals)) or "no variables"
            raise HighsError(
                "Mismatched variables in chain comparison: in `lhs <= expr <= rhs`, lhs and rhs must have the same "
                f"variables with exactly the same coefficients, but lhs has `{lhs_terms}` and rhs has `{rhs_terms}` "
                "(vN is the variable with index N). Coefficients are compared in floating point, so terms written "
                "differently (e.g. `x + x` and `2*x`) can differ slightly. Move the variables into the middle term so "
                "that both bounds are constants, or write two separate constraints."
            )

        if len(LHS_vars) > len(inner.idxs):
            copy = highs_linear_expression()
            copy.idxs = LHS_vars.tolist() + inner.idxs
            copy.vals = LHS_vals.tolist() + [-v for v in inner.vals]
            copy.bounds = (
                (inner.constant or 0.0) - (right.constant or 0.0),
                (inner.constant or 0.0) - (left.constant or 0.0),
            )
        else:
            copy = highs_linear_expression(inner)
            copy.idxs.extend(LHS_vars)
            copy.vals.extend([-v for v in LHS_vals])
            copy.bounds = (
                (left.constant or 0.0) - (copy.constant or 0.0),
                (right.constant or 0.0) - (copy.constant or 0.0),
            )
            copy.constant = None

        return copy


def qsum(
    items: Iterable[HighspyArrayItemTypes],
    initial: HighspyExpressionInputTypes | None = None,
):
    """
    Performs a faster sum for highs_linear_expressions.

    Args:
        items: A collection of highs_linear_expressions or highs_vars to be summed.
    """
    return Highs.qsum(items, initial)

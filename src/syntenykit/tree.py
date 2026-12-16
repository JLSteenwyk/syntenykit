"""Small rooted Newick trees and binary adjacency reconstruction."""

from dataclasses import dataclass
from math import exp, expm1, isfinite, log, inf
import re
from .model import Diagnostic, FormatError


@dataclass(frozen=True)
class Tree:
    root: str
    children: dict[str, tuple[str, ...]]
    lengths: dict[str, float]
    descendants: dict[str, tuple[str, ...]]
    unit_edges: bool

    @property
    def tips(self) -> tuple[str, ...]:
        return self.descendants[self.root]

    def distance(self, a: str, b: str) -> float:
        if a not in self.tips or b not in self.tips:
            raise ValueError("Expected two leaf names.")
        return sum(
            self.lengths[v]
            for v, leaves in self.descendants.items()
            if (a in leaves) != (b in leaves)
        )

    def weights(self, targets: tuple[str, ...]) -> dict[str, float]:
        """Split each edge equally among its informative descendant targets."""
        if len(set(targets)) != len(targets) or not set(targets) <= set(self.tips):
            raise ValueError("Expected unique leaf names.")
        result = dict.fromkeys(targets, 0.0)
        for node, leaves in self.descendants.items():
            hits = [s for s in targets if s in leaves]
            for s in hits:
                result[s] += self.lengths[node] / len(hits)
        total = sum(result.values())
        if targets and not total:
            raise ValueError("All selected paths have length zero.")
        return {s: v / total for s, v in result.items()}


def parse_newick(text: str, *, aliases: dict[str, str] | None = None) -> Tree:
    """Root at the outer parentheses. Edge lengths must be complete or absent."""
    pos = 0
    serial = 0
    children: dict[str, tuple[str, ...]] = {}
    lengths = {}
    descendants: dict[str, tuple[str, ...]] = {}
    flags = set()
    aliases = aliases or {}
    used = set()

    def fail(msg: str) -> FormatError:
        return FormatError(Diagnostic("E_TREE", msg, text.count("\n", 0, pos) + 1))

    def peek() -> str:
        nonlocal pos
        while pos < len(text):
            if text[pos].isspace():
                pos += 1
            elif text[pos] == "[":
                end = text.find("]", pos + 1)
                if end < 0:
                    raise fail("Unclosed Newick comment.")
                pos = end + 1
            else:
                break
        return text[pos : pos + 1]

    def label() -> str:
        nonlocal pos
        if peek() == "'":
            match = re.match(r"'((?:[^']|'')*)'", text[pos:])
            if not match:
                raise fail("Unclosed quoted name.")
            pos += len(match[0])
            return match[1].replace("''", "'")
        token = re.match(r"[^\s(),:;\[\]']+", text[pos:])
        if not token:
            return ""
        pos += len(token[0])
        return token[0]

    def visit(root: bool = False) -> str:
        nonlocal pos, serial
        kids = []
        if peek() == "(":
            pos += 1
            kids.append(visit())
            while peek() == ",":
                pos += 1
                kids.append(visit())
            if peek() != ")" or len(kids) < 2:
                raise fail("Expected at least two children and a closing parenthesis.")
            pos += 1
        name = label()
        if not kids:
            if not name:
                raise fail("Missing tip label.")
            if name in aliases:
                used.add(name)
                name = aliases[name]
        elif not name:
            serial += 1
            name = f"@{serial}"
        if not name.strip() or name in children or any(c in name for c in "\t\r\n"):
            raise fail("Expected unique nonempty tip and internal labels.")
        explicit = peek() == ":"
        length = 1.0
        if explicit:
            pos += 1
            peek()
            token = re.match(
                r"[+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", text[pos:]
            )
            if not token:
                raise fail("Expected a nonnegative branch length.")
            pos += len(token[0])
            length = float(token[0])
            if not isfinite(length) or (not root and length <= 0):
                raise fail("Non-root edge lengths must be finite and positive.")
        if not root:
            flags.add(explicit)
        children[name] = tuple(kids)
        lengths[name] = 0.0 if root else length
        descendants[name] = (
            tuple(t for k in kids for t in descendants[k]) if kids else (name,)
        )
        return name

    try:
        root = visit(True)
    except RecursionError:
        raise fail("Tree nesting exceeds the parser depth limit.") from None
    if not children[root] or peek() != ";":
        raise fail("Expected one rooted Newick tree ending in a semicolon.")
    pos += 1
    if peek():
        raise fail("Unexpected text after Newick tree.")
    if len(flags) != 1 or not isfinite(sum(lengths.values())):
        raise fail("Supply lengths for every edge or none.")
    if set(aliases) != used:
        raise fail("Tip map includes a name absent from the tree.")
    return Tree(root, children, lengths, descendants, False in flags)


@dataclass(frozen=True)
class State:
    parsimony: str
    presence: float
    change: str
    gain: float
    loss: float


def _lse(a: float, b: float) -> float:
    m = max(a, b)
    return m + log(exp(a - m) + exp(b - m)) if m != -inf else -inf


def _winner(costs: list[float], names: tuple[str, ...]) -> str:
    best = min(costs)
    hits = {name for c, name in zip(costs, names) if c == best}
    return next(iter(hits)) if len(hits) == 1 else "uncertain"


def reconstruct(
    tree: Tree, observed: dict[str, int | None], rate: float = 0.1
) -> dict[str, State]:
    """Globally optimal unit-cost states and equal-rate, uniform-root marginal probabilities."""
    if rate <= 0 or not isfinite(rate):
        raise ValueError("Provide a positive finite rate.")
    if set(observed) != set(tree.tips) or any(
        v not in (0, 1, None) for v in observed.values()
    ):
        raise ValueError("Supply 0, 1 or None for every tip.")
    costs: dict[str, list[float]] = {}
    logs: dict[str, list[float]] = {}
    upc: dict[str, list[float]] = {}
    upl: dict[str, list[float]] = {}
    trans = {}
    for v, kids in tree.children.items():
        if kids:
            costs[v] = [sum(upc[k][i] for k in kids) for i in (0, 1)]
            logs[v] = [sum(upl[k][i] for k in kids) for i in (0, 1)]
        else:
            costs[v] = [0.0 if observed[v] in (None, i) else inf for i in (0, 1)]
            logs[v] = [-c for c in costs[v]]
        if v == tree.root:
            continue
        p = -0.5 * expm1(-2 * rate * tree.lengths[v])
        if not p:
            raise ValueError("Rate times edge length is too small.")
        t = trans[v] = (log(1 - p), log(p))
        upc[v] = [min(costs[v][i], costs[v][1 - i] + 1) for i in (0, 1)]
        upl[v] = [_lse(logs[v][i] + t[0], logs[v][1 - i] + t[1]) for i in (0, 1)]
    root = tree.root
    norm = _lse(*logs[root])
    fullc = {root: costs[root]}
    fulll = {root: logs[root]}
    names = ("absent", "present")
    states = {
        root: State(
            _winner(costs[root], names), exp(logs[root][1] - norm), "root", 0.0, 0.0
        )
    }
    for u in reversed(tree.children):
        for v in tree.children[u]:
            # Combine all evidence outside v with each possible endpoint assignment.
            joint_c = []
            joint_l = []
            for a in (0, 1):
                for b in (0, 1):
                    joint_c.append(fullc[u][a] - upc[v][a] + (a != b) + costs[v][b])
                    joint_l.append(
                        fulll[u][a] - upl[v][a] + trans[v][a != b] + logs[v][b]
                    )
            fullc[v] = [min(joint_c[i], joint_c[2 + i]) for i in (0, 1)]
            fulll[v] = [_lse(joint_l[i], joint_l[2 + i]) for i in (0, 1)]

            def prob(x: float) -> float:
                return min(1.0, exp(x - norm))

            states[v] = State(
                _winner(fullc[v], names),
                prob(fulll[v][1]),
                _winner(joint_c, ("stable", "gain", "loss", "stable")),
                prob(joint_l[1]),
                prob(joint_l[2]),
            )
    return states

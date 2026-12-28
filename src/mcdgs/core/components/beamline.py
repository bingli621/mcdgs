"""The beamline of an instrument: its components, by name, in beam order."""

from collections.abc import Mapping
from dataclasses import replace
from typing import Any

from mcdgs.core.utils import format_table, format_value

from .base import Component
from .choppers import NXdisk_chopper
from .misc import Arm
from .optics import Guide_gravity


class Beamline(dict[str, Component]):
    """The components of an instrument by name, in beam order. ``print`` shows where each is.

    A component is set as an attribute, whose name becomes its McStas instance name, and read as
    one: ``beamline.ps1 = chopper(...)`` is the same as ``beamline["ps1"] = chopper(...)``. A new
    one goes at the end, and one of a name already there takes its place.

    Setting a component checks that it is valid (:meth:`validate`). Creating a ``Beamline`` from
    a dict does not, so that it can hold a stretch of the beam only.
    """

    def __getattr__(self, name: str) -> Any:
        """Return the component of that name: ``Any``, as its class is not known from here."""
        try:
            return self[name]
        except KeyError:
            raise AttributeError(f"there is no component {name!r}") from None

    def __setattr__(self, name: str, component: Component) -> None:
        self[name] = component

    def __setitem__(self, name: str, component: Component) -> None:
        """Set a component, naming it.

        Raises
        ------
        TypeError
            If it is not a component.
        ValueError
            If the name is that of a method, such as ``items``, or the components would not be
            valid with it (:meth:`validate`). They are then as they were.
        """
        if not isinstance(component, Component):
            raise TypeError(f"{name} is {component!r}, not a component")
        if hasattr(type(self), name):
            raise ValueError(f"{name}: reserved name; give the component another name")
        self.validate({**self, name: component})
        component.name = name
        super().__setitem__(name, component)

    def validate(self, components: Mapping[str, Component] | None = None) -> None:
        """Check that every component is placed relative to one before it in the beam.

        McStas knows a component only once it is listed.

        Parameters
        ----------
        components:
            Components by name, in beam order. If ``None``, these.

        Raises
        ------
        ValueError
            If a component is placed relative to one that is not there, or that comes after it.
        """
        components = self if components is None else components
        before: set[str | None] = {None}  # None: the lab frame
        for name, component in components.items():
            for reference in (component.at_relative, component.rotated_relative):
                if reference not in before:
                    where = "comes after it" if reference in components else "is not there"
                    raise ValueError(f"{name} is placed relative to {reference!r}, which {where}")
            before.add(name)

    def check_name(self, name: str) -> None:
        """Raise a ``ValueError`` if ``name`` is not the name of a component."""
        if name not in self:
            raise ValueError(f"there is no component {name!r}")

    def get_components(self, *, after: str | None = None, before: str | None = None) -> "Beamline":
        """Return the components of a stretch of the beam, by name, in beam order.

        Parameters
        ----------
        after:
            Name of the component the stretch starts after, itself left out. ``None`` starts at
            the first component.
        before:
            Name of the component the stretch ends before, itself left out. ``None`` ends with
            the last component.

        Returns
        -------
        :
            The components between the two, none if ``before`` does not come after ``after``.

        Raises
        ------
        ValueError
            If ``after`` or ``before`` is not the name of a component.
        """
        for name in (after, before):
            if name is not None:
                self.check_name(name)
        names = list(self)
        start = 0 if after is None else names.index(after) + 1
        stop = None if before is None else names.index(before)
        return Beamline({name: self[name] for name in names[start:stop]})

    def append_components(self, components: Mapping[str, Component]) -> None:
        """Set components under their names, after those there are, in their order.

        Parameters
        ----------
        components:
            Components by name, in beam order, such as the pieces of a guide.

        Raises
        ------
        ValueError
            If a name is already that of a component, or the components would not be valid with
            them (:meth:`validate`); none is then set. To replace a component, in its place, set
            its attribute.
        """
        if taken := [name for name in components if name in self]:
            raise ValueError(f"the beam already has the components {taken}")
        self.validate({**self, **components})
        for name, component in components.items():
            self[name] = component

    def insert_components_after(self, name: str, components: Mapping[str, Component]) -> None:
        """Set components under their names, right after another component.

        Parameters
        ----------
        name:
            Name of the component they follow.
        components:
            Components by name, in beam order.

        Raises
        ------
        ValueError
            If there is no component ``name``, or already one of ``components``, or the components
            would not be valid with them (:meth:`validate`); none is then set.
        """
        downstream = self.get_components(after=name)
        upstream = {n: c for n, c in self.items() if n not in downstream}
        self.validate({**upstream, **components, **downstream})
        self.append_components(components)
        # what followed goes back to the end, after them
        self.remove_components(*downstream)
        self.append_components(downstream)

    def remove_components(self, *names: str) -> None:
        """Remove components.

        Parameters
        ----------
        *names:
            Names of the components.

        Raises
        ------
        ValueError
            If a name is not that of a component, or one that stays is placed relative to one of
            them (:meth:`validate`); none is then removed.
        """
        if missing := [name for name in names if name not in self]:
            raise ValueError(f"there are no components {missing}")
        self.validate({n: c for n, c in self.items() if n not in names})
        for name in names:
            del self[name]

    def place_sample(self, sample: Component | None) -> None:
        """Set a copy of a sample, if there is one, as ``sample``, at ``sample_pos``.

        Its ``at`` and ``rotated`` are then relative to ``sample_pos``. It is called where the
        sample is in the beam: after ``sample_pos`` and before the detectors.

        Parameters
        ----------
        sample:
            The sample. ``None`` does nothing.

        Raises
        ------
        ValueError
            If there is a sample, but no :class:`.Arm` named ``sample_pos`` to place it at.
        """
        if sample is None:
            return
        if "sample_pos" not in [name for name, c in self.items() if isinstance(c, Arm)]:
            raise ValueError("there is no Arm named 'sample_pos' to place the sample at")
        self["sample"] = replace(
            sample, relative="sample_pos", _at_reference=None, _rotated_reference=None
        )

    @property
    def choppers(self) -> dict[str, NXdisk_chopper]:
        """The disk choppers, by name, in beam order."""
        return {n: c for n, c in self.items() if isinstance(c, NXdisk_chopper)}

    def get_upstream_guide_of(self, name: str | None) -> Guide_gravity | None:
        """Return the guide in front of a component, on the source side.

        Parameters
        ----------
        name:
            Name of the component, such as a disk chopper. ``None`` is the end of the beam: the
            place of the component set next.

        Returns
        -------
        :
            The last :class:`.Guide_gravity` before it, or ``None`` if there is none.

        Raises
        ------
        ValueError
            If ``name`` is not the name of a component.
        """
        upstream = self.get_components(before=name).values()
        guides = [c for c in upstream if isinstance(c, Guide_gravity)]
        return guides[-1] if guides else None

    def table(
        self,
        positions: Mapping[str, list[float]] | None = None,
        angles: Mapping[str, list[float]] | None = None,
    ) -> str:
        """Return the placement of each component as a table.

        Parameters
        ----------
        positions:
            The lab-frame position of each component, by name, shown in a column after its
            placement. ``None`` leaves the column out.
        angles:
            Its angles in the lab frame, by name, shown in a last column. ``None`` leaves the
            column out.
        """
        headers = ["name", "component", "at", "at_relative", "rotated", "rotated_relative"]
        rows = [
            # four fixed columns, whether or not the references differ; "-": the lab frame
            [
                name,
                c.component_name,
                format_value(c.at),
                c.at_relative or "-",
                format_value(c.rotated),
                c.rotated_relative or "-",
            ]
            for name, c in self.items()
        ]
        for header, values in (("position", positions), ("angles", angles)):
            if values is not None:
                headers.append(header)
                for row in rows:
                    row.append(format_value(values[row[0]]))
        return format_table(headers, rows)

    def __str__(self) -> str:
        return self.table()

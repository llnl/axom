Specifying Shapes
=================

"Shaping", or "painting", is the process of adding non-conformal material
regions to a mesh. Traditionally, this has been done in code-specific formats
by each code that provides such a capability. Axom's Klee library provides
a way to read shape specifications in YAML or Lua files and apply the specified
geometry to a mesh.

Basics
------
Shapes in Klee are specified as a list. Each shape specifies its :code:`name`
and :code:`material`, as well as a description of its geometry.

In addition to the shapes themselves, a file must specify the number of
dimensions of the shapes (only 2 and 3 are allowed). This will be important
later when specifying transformations and slices.

.. code-block:: yaml

    dimensions: 3

    shapes:
      - name: wheel
        material: steel
        geometry:
          format: stl
          path: wheel.stl
          units: cm
      - name: windshield
        material: glass
        geometry:
          format: stl
          path: windshield.stl
          units: in


The above example describes a series of 3D shapes. The first is a wheel
made of steel. Its geometry is specified in an STL file named :code:`wheel.stl`.
Since STL files don't have units embedded in them, we must specify them.
The second shape is named "windshield", is made of "glass", and its geometry
is specified in :code:`windshield.stl`. Note that Klee does not specify
what a particular material means. A material is simply a label which can
be used by a host code to apply properties to part of a mesh.

Lua input files
***************
Klee can also read Lua input files when Axom is configured with :code:`AXOM_ENABLE_LUA=ON`
and Sol support. Lua files use the same Klee schema as YAML files.
Klee evaluates the Lua once, when the input file is read, and then passes the
resulting values to Inlet. It does not re-evaluate the Lua during later loops,
timesteps, or shape-processing operations.

File-based reads use an explicit :code:`axom::klee::InputFormat` when provided.
Otherwise they infer the format from the file extension 
(:code:`.yaml`, :code:`.yml`, or :code:`.lua`) when present, and default to YAML.
Similarly, stream-based reads are YAML by default unless the caller passes :code:`axom::klee::InputFormat::Lua`.

The following YAML and Lua inputs are equivalent:

.. code-block:: yaml

    dimensions: 3

    shapes:
      - name: windshield
        material: glass
        geometry:
          format: stl
          path: windshield.stl
          units: cm
          operators:
            - rotate: 90
              axis: [0, 1, 0]
              center: [0, 0, -10]
            - translate: [10, 20, 30]

.. code-block:: lua

    dimensions = 3

    shapes = {
      {
        name = "windshield",
        material = "glass",
        geometry = {
          format = "stl",
          path = "windshield.stl",
          units = "cm",
          operators = {
            { rotate = 90, axis = {0, 1, 0}, center = {0, 0, -10} },
            { translate = {10, 20, 30} }
          }
        }
      }
    }

Lua can compute values while it builds the input tables. In this example,
the translation has two or three components depending on :code:`dim`.

.. code-block:: lua

    local dim = 2
    local r = 4.0
    local z = 8.0
    local x = 1.0
    local y = 2.0

    dimensions = dim

    shapes = {
      {
        name = "part",
        material = "steel",
        geometry = {
          format = "stl",
          path = "part.stl",
          units = "cm",
          operators = {
            { translate = (dim == 2) and {r, z} or {x, y, z} }
          }
        }
      }
    }

Use :code:`local` for helper functions and constants defined in the deck.
Klee checks global names against its input schema, preloaded globals,
and names explicitly exported by the initialization chunk.

Operator callbacks
^^^^^^^^^^^^^^^^^^
Selected operator fields accept Lua functions that take no arguments.
When reading a valid deck, :code:`readShapeSet` calls each callback once per
field, even if several fields use the same function. The returned
:code:`ShapeSet` stores the resulting operators and does not retain the callbacks.

Klee applies operators in list order. Within a single operator, callbacks must
not depend on the order in which Klee evaluates the fields. Klee constructs
:code:`named_operators` before :code:`shapes`, and each :code:`ref` reuses the
referenced operator without evaluating its callbacks again.

To let Klee compute the translation when it constructs the operator, replace
the :code:`translate` entry in the preceding example with this callback.

.. code-block:: lua

    {
      translate = function()
        if dim == 2 then
          return {r, z}
        end
        return {x, y, z}
      end
    }

Only the following operator fields accept callbacks.

.. list-table::
   :header-rows: 1
   :widths: 65 35

   * - Fields
     - Return type
   * - :code:`translate`, :code:`axis`, :code:`center`, :code:`scale`,
       :code:`slice.origin`, :code:`slice.normal`, :code:`slice.up`
     - Numeric table or :code:`Vector.new(...)`
   * - :code:`rotate`, :code:`slice.x`, :code:`slice.y`, :code:`slice.z`
     - Number
   * - :code:`convert_units_to`, :code:`ref`
     - String

Klee applies the same operator checks to callback results and literal values.
A 3D rotation axis and the normal and up vectors of a slice must have finite,
nonzero lengths that allow normalization. The slice normal and up vectors
must be perpendicular. A :code:`ref` must name an operator whose input
dimension matches the geometry at that step. A :code:`convert_units_to`
callback must return a recognized unit name.

Numeric tables returned by callbacks must have consecutive integer keys
starting at one and no other entries. The component count must match the
operator's input dimension.
For uniform scaling in Lua, use a one-entry table such as :code:`{2.0}`.
Returning the number :code:`2.0` alone is invalid.

Lua initialization
^^^^^^^^^^^^^^^^^^
Use :code:`axom::klee::LuaInputOptions` to supply values and helper functions
from the calling application. Each call to :code:`readShapeSet` runs the
initialization chunk once before evaluating the Lua deck. The chunk must
return a table whose entries become mutable globals in the deck.

The following example exports a dimension and a callback that captures
the local variable :code:`lift`. The optional label :code:`runtime_initialization`
identifies the chunk in error messages.

.. code-block:: c++

    axom::klee::LuaInputOptions options;
    options.initialization = axom::klee::LuaInitializationChunk {
      R"(
        local lift = 3.0

        return {
          dimensions = 3,
          offset = function() return {0.0, lift, 0.0} end
        }
      )",
      "runtime_initialization"
    };
    auto shapeSet = axom::klee::readShapeSet("shape.lua", options);

The file :code:`shape.lua` can now use :code:`offset` directly as a translation
callback. The chunk supplies :code:`dimensions`, so the deck can omit it.

.. code-block:: lua

    shapes = {
      {
        name = "part",
        material = "steel",
        geometry = {
          format = "stl",
          path = "part.stl",
          units = "cm",
          operators = {
            { translate = offset }
          }
        }
      }
    }

This example translates the part by 3 cm along the y-axis.
The deck can reassign exported globals and modify exported tables.
Assigning a global in the chunk, even through :code:`_G`,
leaves it private to the chunk unless the chunk exports it.
Exported functions retain access to the chunk's local variables and environment.

Export names must be ASCII Lua identifiers. Lua keywords and preloaded
globals such as :code:`math`, :code:`package`, and :code:`Vector` are reserved.
Exported values keep their Lua types, including integers and userdata
such as :code:`Vector.new(1, 2)`, even inside tables. Klee validates field
values and callback results as usual.

For streams, pass :code:`axom::klee::InputFormat::Lua` before the options.
Supplying an initialization chunk for YAML input raises :code:`KleeError`.

.. warning::

   Only use trusted chunks and decks. The chunk runs in a separate environment,
   but both environments share preloaded objects. Assigning :code:`math = {}`
   in the chunk changes only its own binding. Assigning :code:`math.x = 1`
   changes the table visible to the deck. See :ref:`Inlet's Lua input warning <inlet_readers_label>`.

Each read starts with fresh Lua state. If every MPI rank must produce the same shapes,
supply the same chunk and deck on every rank and ensure both evaluate deterministically.

Error reporting
***************

Common Lua input errors are reported as Klee parsing errors.
A Lua input file read without Lua support reports:

.. code-block:: text

    Lua input files require Axom configured with AXOM_ENABLE_LUA=ON and Sol library support. Rebuild Axom with Lua enabled or convert the file to YAML.

Unsupported file extensions are rejected before parsing, and unexpected top-level globals
or syntax errors are reported during Inlet verification or Lua evaluation.
Unknown nested fields follow the same Inlet schema strictness rules as YAML input.

Klee validates user-provided YAML and Lua input files while reading them.
When validation fails, Klee reports the problem by throwing an exception,
usually :code:`axom::klee::KleeError`.

During :code:`readShapeSet`, Klee converts errors delivered to the active
SLIC logger's error stream into :code:`KleeError`. These include Lua execution
and return-type errors reported by Inlet. Klee preserves the caller's abort settings.
Warnings continue to follow the caller's logging policy.

.. important::

   If your application initializes SLIC, enable error logging on the active
   logger before reading input. For example, after :code:`axom::slic::initialize()`,
   call :code:`axom::slic::setLoggingMsgLevel(axom::slic::message::Error)`
   or choose a more verbose level. With error logging disabled, Klee cannot
   intercept SLIC errors and the caller's abort policy applies.

Using exceptions lets Klee return detailed feedback at the point where the invalid input is detected, 
including the input path reported by Inlet.

Callers that read input files should catch :code:`axom::klee::KleeError` and display :code:`what()`
or inspect :code:`getErrors()` when multiple verification errors are available.
Klee may still throw standard exceptions such as :code:`std::logic_error` or :code:`std::invalid_argument`
for programming errors or inconsistent manually constructed objects.

If a callback fails, the diagnostic identifies the field, owning shape or
named operator, and operator location. For example, calling
:code:`error("missing offset")` in the translation callback above produces
a message like this.

.. code-block:: text

    Error evaluating callback for 'translate' in shape 'part' operator 1: [Inlet] Lua function call failed: part.lua:21: missing offset

Paths
*****
The paths specified in shapes are specified either as absolute paths
(begin with a :code:`/`), or as relative paths. Absolute paths are evaluated
as absolute paths in the file systems. Relative paths are evaluated relative
to the Klee input file (not the current working directory). For example, in the
file :code:`/path/to/my_shapes.yaml`, the table below illustrates how
different paths would be specified.

+---------------------------------+-----------------------------+
| Path in /path/to/my_shapes.yaml | Path in file system         |
+=================================+=============================+
| /an/absolute/path.stl           | /an/absolute/path.stl       |
+---------------------------------+-----------------------------+
| just_a_file.stl                 | /path/to/just_a_file.stl    |
+---------------------------------+-----------------------------+
| dir/and/a/file.stl              | /path/to/dir/and/a/file.stl |
+---------------------------------+-----------------------------+

Changing Dimensions on a Per-Shape Basis
****************************************
Some problem setups can require operating on shapes of different dimensions.

In addition to the global :code:`dimensions` field, Klee provides a per-shape override 
mechanism for the dimension of a shape via the :code:`geometry/dimensions` field

.. code-block:: yaml

    dimensions: 2

    shapes:
      - name: wheel
        material: steel
        geometry:
          format: stl
          path: wheel.stl
          dimensions: 3
          units: cm

In the above snippet, the overall dimension of the problem is `2`, but the `wheel`
shape is 3-dimensional.
In such cases, the user code is responsible for conversions between
the shape dimension (e.g. the dimension in the specified file format) and the problem dimension
(i.e. the dimension of the computational mesh).

Alternatively, some :code:`operators` (described below), can handle the conversion 
from the shape's dimension and the problem dimension.
For example, the input to the :code:`slice`` operator is a three-dimensional shape
and the output is a two-dimensional shape. This is specified via the 
:code:`start_dimensions` field on the :code:`geometry` of a :code:`shape`.
After the `operators` have been applied, the (end) dimension of the shape
will match that of the (global or per-shape) `dimensions`.

.. code-block:: yaml

    dimensions: 2

    shapes:
      - name: wheel
        material: steel
        geometry:
          format: stl
          path: wheel.stl
          start_dimensions: 3
          units: cm
          operators:
            - slice:
                x: 10


Overlay Rules
-------------
Shapes are added to meshes in the order in which they appear in the input file.
By default, each one replaces all materials that occupy the space specified by
its geometry file. This can be overridden by using the :code:`replaces`
and :code:`does_not_replace` properties.

.. code-block:: yaml

    dimensions: 3
    units: cm

    shapes:
      - name: wheel
        material: steel
        replaces: [rubber, air]
        geometry:
          format: stl
          path: wheel.stl
      - name: windshield
        does_not_replace: [steel]
        material: glass
        geometry:
          format: stl
          path: windshield.stl

In the example above, the wheel would only replace rubber and air. Any other
materials that happen to be in the same space as it would be left untouched.
The windshield would replace everything except steel. 

.. warning::

   It is an error to specify both :code:`replaces` and :code:`does_not_replace` 
   for the same shape.


Operators
---------

When assembling complex geometries, it is often the case that different parts
are specified in different coordinate systems. For example, a description
of the wheel of a car might be specified around its center, not its position
relative to the rest of the car. To help with this, Klee provides a mechanism
to apply transformations to shapes.

.. code-block:: yaml

    dimensions: 3

    shapes:
      - name: windshield
        material: glass
        geometry:
          format: stl
          path: windshield.stl
          units: cm
          operators:
            - rotate: 90
              axis: [0, 1, 0]
              center: [0, 0, -10]
            - translate: [10, 20, 30]

In the example above, the wheel is rotated 90 degrees counterclockwise
around an axis centered at the point :code:`(0, 0, -10)` and pointing in the
direction of the vector :code:`(0, 1, 0)`. It is then translated by the
vector :code:`(10, 20, 30)`.

Regardless of whether the geometry file has embedded units and what those may
be, units must be specified whenever specifying operators. These are the
units that will be used to interpret any lengths and points specified in
operators. Units may be specified in one of two ways: by specifying
:code:`units`, or by specifying :code:`start_units` and :code:`end_units`.
Specifying :code:`units` is the same as giving the same value for
:code:`start_units` and :code:`end_units`. Being able to change units is
useful for situations where your geometry file is in one set units, but
you're thinking about your larger assembly in another set of units.
For example:

.. code-block:: yaml

    dimensions: 3

    shapes:
      - name: windshield
        material: glass
        geometry:
          format: stl
          path: windshield.stl
          start_units: in
          end_units: ft
          operators:
            # Orient the windshield about its own coordinate system,
            # working in its native units (inches)
            - translate: [10, 20, 30]  # inches
            - rotate: 90
              axis: [0, 1, 0]
              center: [0, 0, -10]  # inches
            # switch to feet to put in the right place while thinking of
            # of the car in car in different units
            - convert_units_to: ft
            - translate: [2, 3, 4]  # feet

It is an error if the :code:`end_units` do not match the units after the
last operator.

Supported Operators
*******************
The supported operators are listed below. Unless otherwise specified,
the only difference between the 2D and 3D versions are that whenever points
or vectors are expected, the points and vectors must be of the dimensionality
specified by the Klee input.

Operators take the form of :code:`operator_name: value`, where
:code:`operator_name` is the name of the operator, and
:code:`value` is the value specifying the parameters of the operation.
Operators may also have additional required or optional parameters.

* Translations

  :description: Translate the shape by a given vector.
  :name: :code:`translate`
  :value: a vector specifying the amount by which to translate the shape
  :example:
    ::

        # Translate by vector (1, 2, 3)
        translate: [1, 2, 3]

* Rotations

  :description: Rotate the shape by a given amount around a specified axis
  :name: :code:`rotate`
  :value: an angle, in degrees by which the shape will be rotated
    counterclockwise.
  :additional required parameters:
    :axis: (3D only) the nonzero axis of rotation
  :optional arguments:
    :center: a point specifying the center of rotation
  :example:
    ::

        # Rotate 45 degrees counterclockwise around the ray passing through
        # the point (1, 2, 3) and pointing in the direction of the vector
        # (4, 5, 6)
        rotate: 45
        center: [1, 2, 3]
        axis: [4, 5, 6]

* Scaling

  :description: Scale the shape by a specified amount
  :name: :code:`scale`
  :value: a vector specifying the amount by which to scale in each dimension,
    or a single value specifying by which to scale in all dimensions
  :optional arguments:
    :center: a point specifying the center relative to which to scale.
      If omitted, scaling is performed relative to the origin.
  :example:
    ::

        # Scale by 2x in the x direction 0.5x in y, and 1.5x in z
        scale: [2.0, 0.5, 1.5]

        # Scale by 2x in every direction relative to the point (1, 2, 3)
        scale: 2.0
        center: [1, 2, 3]

* Changing Units

  :description: Change the units in which subsequent operators are expressed.
    This is the same as scaling by the appropriate factor.
  :name: :code:`convert_units_to`
  :value: the name of the units to convert to. Must be one of the named units.
  :example:
    ::

      geometry:
        ...
        start_units: in
        end_units: cm
        operators:
          - translate: [2, 3]  # in inches
          - convert_units_to: cm  # same as scale: 2.54
          - translate: [5, 6]  # in centimeters

* Slices

  :description: Slice a 3D object and convert it into a 2D object. This is
    accomplished by defining a cut plane which will be used to determine
    what slice of the geometry to take. In addition, a point on the plane
    is picked as the new origin, and a vector is used to specify how the
    plane should be oriented with the 2D axes.
  :name: :code:`slice`
  :value: an object with the the following properties

    :origin: the point to use as the origin of the new coordinate system
    :normal: a vector normal to the slice plane
    :up: a vector which will be mapped to the positive Y direction on the cut plane.
  :optional arguments:
    :x: a single value specifying that the cut plane perpendicular to the
      x-axis at this value. See defaults table below.
    :y: a single value specifying that the cut plane perpendicular to the
      y-axis at this value. See defaults table below.
    :z: a single value specifying that the cut plane perpendicular to the
      z-axis at this value. See defaults table below.

    If a plane is specified by just giving "x", "y", or "z", then the origin,
    normal, and up vectors are given the default values specified
    in the table below. They can be overridden so long as the origin is still
    on the plane, and the normal is a multiple of the default normal.

    +------------------+-----------------------+-------------------+-------------------+
    | Usage            | :code:`origin`        | :code:`normal`    | :code:`up`        |
    +==================+=======================+===================+===================+
    | :code:`x: <val>` | :code:`(<val>, 0, 0)` | :code:`(1, 0, 0)` | :code:`(0, 0, 1)` |
    +------------------+-----------------------+-------------------+-------------------+
    | :code:`y: <val>` | :code:`(0, <val>, 0)` | :code:`(0, 1, 0)` | :code:`(1, 0, 0)` |
    +------------------+-----------------------+-------------------+-------------------+
    | :code:`z: <val>` | :code:`(0, 0, <val>)` | :code:`(0, 0, 1)` | :code:`(0, 1, 0)` |
    +------------------+-----------------------+-------------------+-------------------+

  :example:
    ::

        # Cut a 3D object with a plane that passes through the point
        # [10, 20, 30] and is normal to the vector [4, 5, 6]. The vector
        # [-5, 4, 0] will be mapped to the positive Y axis. [10, 20, 30] will
        # be mapped to the origin.
        slice:
          origin: [10, 20, 30]
          normal: [4, 5, 6]
          up: [-5, 4, 0]

Named Operators
***************
It can often be useful to name and reuse operators. For example, you may
have several parts of an assembly specified in one coordinate system
that you then need to transform to another. To enable reuse, we provide
support for named operators.

Named operators are specified via the top-level :code:`named_operators`
object. This is a list where each entry has the following values:

:name (required): the name of the operator. This is how it is referenced later.
:value (required): A list of operators. This is identical to the
  :code:`operators` entry in the :code:`geometry` object of a :code:`shape`.
:start_dimensions (optional): the number of initial dimensions of the
  operator. Must be 2 or 3. If not specified, the number of dimensions of the
  document is used.
:units (required, must specify this or start_units and end_units): the units in
  which the operator is specified
:start_units (optional, must specify this or units): the units in which the
  first operator is specified
:end_units (optional, must specify this or units): the units in which the
  last operator is specified. It is an error if the units aren't properly
  converted to `end_units` after applying all operations.

Lua named operators accept the same callback fields as shape operators.
Klee constructs them before shapes and shares the resulting operators through :code:`ref`.
Their callbacks cannot depend on the shape that later uses them.

The example below demonstrates how to create and then use a named operator.
Notice how we can use multiple :code:`ref` entries in the list of
operators and we can intermix these with other operators as needed.

.. code-block:: yaml

    dimensions: 2

    named_operators:
      - name: MyFirstOperator
        units: cm
        value:
          - translate: [10, 20]
          - scale: 1.5
      - name: AnotherOperator
        unit: cm
        value:
          - translate: [30, 40]

    shapes:
      - name: wheel
        material: steel
        geometry:
          format: c2c
          path: wheel.contour
          units: cm
          operators:
            - ref: MyFirstOperator
            - rotate: 90
            - ref: AnotherOperator

An important thing to note is that the units of the named operator and
the shape that uses it do not have to match. The appropriate conversions
will be done automatically if needed. This allows you to not worry about how
the transformation was defined when you use it.

.. code-block:: yaml

    dimensions: 2

    named_operators:
      - name: MySampleOperator
        start_units: cm
        end_units: mm
        value:
          - translate: [10, 20]  # cm
          - convert_units_to: mm
          - translate: [30, 40]  # mm
    shapes:
      - name: wheel
        material: steel
        geometry:
          format: c2c
          path: wheel.contour
          units: in
          operators:
            # Automatic conversion from in to cm
            - ref: MySampleOperator
            # Automatic conversion from mm to in
            - translate: [50, 60]  # in



In addition to using :code:`ref` in an individual shape's operators, you
can also use it in other named operators. The only restriction is that it
be defined in the list before it is used. For Lua input, this restriction also
applies when a :code:`ref` callback returns the operator name.

.. code-block:: yaml

    dimensions: 2
    units: cm

    named_operators:
      - name: SomeOperator
        units: cm
        value:
          - translate: [10, 20]
          - scale: 1.5
      - name: AnotherOperator
        units: cm
        value:
          - rotate: 90
          - ref: SomeOperator

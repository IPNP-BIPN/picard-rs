import java.lang.reflect.Field;
import java.lang.reflect.Method;
import java.util.Collection;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

import joptsimple.OptionParser;
import joptsimple.OptionSpec;
import org.broadinstitute.barclay.argparser.CommandLineArgumentParser;
import org.broadinstitute.barclay.argparser.LegacyCommandLineArgumentParser;
import org.broadinstitute.barclay.argparser.NamedArgumentDefinition;

/**
 * The names each of Picard's two parsers accepts, per tool.
 *
 * A `NAME=value` command line is parsed by `LegacyCommandLineArgumentParser`, which looks every
 * name up, upper-cased, in its private `optionMap`. A key of that map is a name the parser
 * accepts and nothing else is, so the map is dumped rather than the documentation: the hidden
 * `DROP_MISSING_CONTIGS` of `BedToIntervalList` is in it and in no inventory, and
 * `MarkDuplicatesWithMateCigar` has no `TAGGING_POLICY` although `MarkDuplicates` does.
 *
 * A command line with a `-` word is parsed by Barclay's own parser, which declares `help`,
 * `version`, `arguments_file` and `showHidden` besides, and looks names up in the case they are
 * declared in. The `named` rows are its arguments, in the order it sets their values, which
 * is the order it refuses them in: `propagateParsedValues` walks jopt's `OptionSet.asMap()`, a
 * `HashMap`. Each holds what a refusal prints of the argument (jopt's name for it, its short and
 * annotated names, its long name, its class, an enum's `getOptionsAsDisplayString`) and what
 * decides one: whether it is a flag, a collection or a primitive, and its range.
 *
 * What the legacy parser checks is the `option` rows, in `optionDefinitions` order, which is the
 * order `checkNumArguments` reports the first failure in. Of a value: whether the option is a
 * collection (a single value set twice is refused) and optional (`null` for a required one is
 * refused), and the type `constructFromString` builds the value with (an enum takes one of its
 * constants, a number refuses what its `String` constructor refuses). Of the whole line: how many
 * elements a collection may hold and starts with, and the option's mutex partners.
 *
 * What Barclay's parser checks once every word is read is the `validate` rows, one per
 * definition that is required or has a mutex partner, in `getNamedArgumentDefinitions` order,
 * which is the order `validateArguments` reports the first failure in: an argument given with a
 * mutex partner, or a required one not given (a collection: left empty) with none of its partners
 * given.
 *
 * Both parsers complete the annotations' mutex lists: an option another one names has it for a
 * partner too. The lists are therefore the parsers' own, in the order each iterates them, because
 * the messages print them.
 *
 * Rows: `legacy <tool> <key> <long name>`,
 * `option <tool> <long name> <collection> <optional> <type> <enum constants> <min elements>
 * <max elements> <elements it starts with> <mutex,...>`,
 * `named <tool> <jopt name> <short> <annotated> <long name> <field, upper-cased> <flag>
 * <collection> <primitive> <optional> <class> <min> <max> <allowed values, escaped>`,
 * `validate <tool> <full name> <collection> <optional> <starts empty> <mutex,...>`, and
 * `positional <tool> <min> <max>` for a tool that takes positional words.
 */
public class CommandLineDeclarationsDump {
    public static void main(final String[] args) throws Exception {
        System.out.println("# CommandLineDeclarationsDump: the names Picard's two parsers accept, per tool");
        for (final Map.Entry<String, Class<?>> entry : Declarations.tools().entrySet()) {
            final String tool = entry.getKey();
            final CommandLineArgumentParser barclay = Declarations.barclay(entry.getValue());
            final List<NamedArgumentDefinition> named = barclay.getNamedArgumentDefinitions();
            final LegacyCommandLineArgumentParser parser = Declarations.legacy(entry.getValue());
            final Map<String, Object> map = (Map<String, Object>) Declarations.read(parser, "optionMap");
            for (final Map.Entry<String, Object> option : new TreeMap<>(map).entrySet()) {
                System.out.println("legacy\t" + tool + "\t" + option.getKey() + "\t" + Declarations.read(option.getValue(), "name"));
            }
            final Method underlying = LegacyCommandLineArgumentParser.class.getDeclaredMethod("getUnderlyingType", Field.class);
            underlying.setAccessible(true);
            for (final Object definition : (List<?>) Declarations.read(parser, "optionDefinitions")) {
                final Field field = (Field) Declarations.read(definition, "field");
                final Class<?> type = (Class<?>) underlying.invoke(parser, field);
                final Object value = field.get(Declarations.read(definition, "parent"));
                final StringBuilder constants = new StringBuilder();
                if (type.isEnum()) {
                    for (final Object c : type.getEnumConstants()) {
                        if (constants.length() > 0) constants.append(',');
                        constants.append(((Enum<?>) c).name());
                    }
                }
                System.out.println("option\t" + tool + "\t" + Declarations.read(definition, "name")
                    + "\t" + Declarations.read(definition, "isCollection") + "\t" + Declarations.read(definition, "optional")
                    + "\t" + type.getName() + "\t" + constants
                    + "\t" + Declarations.read(definition, "minElements") + "\t" + Declarations.read(definition, "maxElements")
                    + "\t" + (value instanceof Collection ? ((Collection<?>) value).size() : 0)
                    + "\t" + String.join(",", (Set<String>) Declarations.read(definition, "mutuallyExclusive")));
            }
            for (final OptionSpec<?> spec : ((OptionParser) call(CommandLineArgumentParser.class, barclay, "getOptionParser")).parse().asMap().keySet()) {
                final NamedArgumentDefinition definition = barclay.getNamedArgumentDefinitionByAlias(spec.options().get(0));
                final Class<?> type = definition.getUnderlyingFieldClass();
                final Object allowed = type.isEnum() ? call(definition.getClass().getSuperclass(), definition, "getOptionsAsDisplayString") : "";
                System.out.println(String.join("\t", "named", tool, String.join("/", spec.options()), definition.getShortName(),
                    definition.getFullName(), definition.getLongName(), definition.getUnderlyingField().getName().toUpperCase(),
                    "" + definition.isFlag(), "" + definition.isCollection(),
                    "" + definition.getUnderlyingField().getType().isPrimitive(), "" + definition.isOptional(), type.getSimpleName(),
                    "" + definition.getMinValue(), "" + definition.getMaxValue(), CommandLineDump.escape((String) allowed)));
            }
            for (final NamedArgumentDefinition definition : named) {
                final Set<String> mutex = definition.getMutexTargetList();
                if (definition.isControlledByPlugin() || (definition.isOptional() && mutex.isEmpty())) continue;
                final Object value = definition.getArgumentValue();
                // validateArguments counts a scalar missing only while its value is null, so a default satisfies it.
                final boolean empty = definition.isCollection()
                    ? value == null || ((Collection<?>) value).isEmpty()
                    : value == null;
                System.out.println("validate\t" + tool + "\t" + definition.getLongName() + "\t" + definition.isCollection()
                    + "\t" + definition.isOptional() + "\t" + empty + "\t" + String.join(",", mutex));
            }
            if (Declarations.takesPositional(parser)) {
                System.out.println("positional\t" + tool + "\t" + Declarations.read(parser, "minPositionalArguments")
                    + "\t" + Declarations.read(parser, "maxPositionalArguments"));
            }
        }
    }
    /** A method of Barclay's that nothing public calls. */
    static Object call(final Class<?> owner, final Object on, final String name) throws Exception {
        final Method method = owner.getDeclaredMethod(name);
        method.setAccessible(true);
        return method.invoke(on);
    }
}

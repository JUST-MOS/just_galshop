import argparse
import importlib.resources


def main(argv=None):
    """Run the galshop CLI from argv (None uses sys.argv); return None."""
    parser = argparse.ArgumentParser(prog='galshop')
    parser.add_argument('--defaults', action='store_true', help='print the default YAML configuration')
    subparsers = parser.add_subparsers(dest='command')

    init_parser = subparsers.add_parser('init', help='create a new configuration file')
    init_parser.add_argument('path', nargs='?', default='config.yaml')
    init_parser.add_argument('--full', action='store_true')

    for command in ('hod', 'sfh', 'sed', 'assign', 'photometry', 'observe', 'random', 'status'):
        command_parser = subparsers.add_parser(command)
        command_parser.add_argument('path')

    auto_parser = subparsers.add_parser('auto')
    auto_parser.add_argument('path')
    auto_parser.add_argument('--dry-run', action='store_true')

    args = parser.parse_args(argv)

    if args.defaults:
        print(importlib.resources.read_text(__package__, 'default.yaml'), end='')
        return

    if args.command is None:
        parser.error('a command is required')

    if args.command == 'init':
        from .settings import init_config
        init_config(args.path, args.full)
        return

    from .stages import Pipeline

    with Pipeline(args.path) as p:
        if args.command == 'status' or (args.command == 'auto' and args.dry_run):
            print(p.status())
        else:
            getattr(p, args.command)()
            print(f'{args.command} complete')
            print(p.workdir)


if __name__ == '__main__':
    main()
